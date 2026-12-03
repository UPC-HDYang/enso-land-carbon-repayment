#!/usr/bin/env python3
"""Direction C (docs/RESEARCH_DESIGN_C_ASYM_20261117.md, sha256 c0d4abc0…a899), sections 4.3 and 9: CMIP6 download and reduction on
a workstation.

plan: selection from the design-time ESGF snapshot (fetch/cmip6_meta_20261117/esgf_inventory.json) -> cmip6_work/plan.json.
run:  for every selected dataset, list its files on the DKRZ index (newest version held by a DKRZ or CEDA data node); download each file
      from DKRZ, else CEDA (no other nodes; HTTP 403 is never bypassed through the other node), each into a new empty directory; check
      the ESGF checksum; reduce to monthly series (global and tropical land NBP in PgC per month, Nino-3.4 from ts or tos, tropical land
      tas and pr); delete the file. A complete dataset is written as one npz, copied to processed/cmip6_asym/<model>/ and added
      to SHA256SUMS; raw files go to MANIFEST_raw.tsv, failures to EXCLUSIONS.tsv.
Usage: python3 -I cmip6_prep.py plan | run [--workers 2] [--only MODEL ...]
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
import uuid
from multiprocessing import Pool
from pathlib import Path
from urllib.parse import urlencode

import cftime
import netCDF4
import numpy as np

EC = Path(__file__).resolve().parents[1]
WORK = EC/'fetch/cmip6_work'
DL, PARTS, FXD, OUTD = WORK/'dl', WORK/'parts', WORK/'fx', WORK/'out'
LOG = WORK/'cmip6_prep.log'
INV = EC/'fetch/cmip6_meta_20261117/esgf_inventory.json'
WEIGHTS = EC/'fetch/cmip6_ref/transcom_land_weights_4x5.nc'
DESIGN_SHA = 'c0d4abc099ac68889eca941d406110e2dc2d39dfd46b37deda5a27c60d3fa899'
INDEX = 'https://esgf-data.dkrz.de/esg-search/search'
PROCESSED = EC/'processed/cmip6_asym'
MODELS = ['ACCESS-ESM1-5', 'CESM2', 'CESM2-FV2', 'CESM2-WACCM', 'CESM2-WACCM-FV2', 'CMCC-CM2-SR5', 'CMCC-ESM2', 'CNRM-ESM2-1', 'CanESM5',
          'CanESM5-CanOE', 'EC-Earth3-Veg', 'EC-Earth3-Veg-LR', 'GISS-E2-1-G', 'INM-CM4-8', 'INM-CM5-0', 'IPSL-CM5A2-INCA', 'IPSL-CM6A-LR',
          'IPSL-CM6A-MR1', 'MIROC-ES2L', 'MPI-ESM-1-2-HAM', 'MPI-ESM1-2-LR', 'MRI-ESM2-0', 'NorCPM1', 'NorESM2-LM', 'SAM0-UNICON', 'TaiESM1',
          'UKESM1-0-LL', 'UKESM1-1-LL']
EXCLUDED = {'IPSL-CM5A2-INCA': 'no sftlf on the index (design 4.3)', 'UKESM1-1-LL': 'no areacella or sftlf on the index (design 4.3)'}
S5 = ('CanESM5', 'MPI-ESM1-2-LR', 'UKESM1-0-LL')      # S5: tos of the historical first member (see ASYM_LOG.md)
NODES = (('dkrz', 'dkrz.de'), ('ceda', 'ceda.ac.uk'))
TROP = [2, 4, 5, 8]                                   # SA_tropical, N_Africa, S_Africa, Trop_Asia (r1_regional_products.REGIONS)
LAT45 = np.concatenate([[-90.], -88.+4.*np.arange(45), [90.]])
LON45 = -182.5+5.*np.arange(73)
UNITS = {'nbp': 'kg m-2 s-1', 'ts': 'K', 'tas': 'K', 'pr': 'kg m-2 s-1', 'tos': 'degC'}


class Excl(Exception):
    pass


def log(msg):
    WORK.mkdir(parents=True, exist_ok=True)
    with open(LOG, 'a') as f:
        f.write('%s [%d] %s\n' % (time.strftime('%Y-%m-%dT%H:%M:%S'), os.getpid(), msg))


def digest(p, algo='sha256'):
    h = hashlib.new(algo)
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


SCRIPT_SHA = digest(Path(__file__).resolve())


def esgf(params):
    q = dict(params, project='CMIP6', latest='true', format='application/solr+json')
    url = INDEX+'?'+urlencode(q, doseq=True)
    err = ''
    for k in range(6):
        r = subprocess.run(['curl', '-sS', '--max-time', '120', url], capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.startswith('{'):
            return json.loads(r.stdout)['response']
        err = r.stderr[:200]
        time.sleep(15*(k+1))
    raise RuntimeError('ESGF search failed: '+err)


def mkey(m):
    return tuple(int(x) for x in re.findall(r'\d+', m))


def exclude(model, what, reason):
    line = '\t'.join([model, what, reason.replace('\t', ' '), time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())])
    with open(WORK/'EXCLUSIONS.tsv', 'a') as f:
        f.write(line+'\n')
    PROCESSED.mkdir(parents=True, exist_ok=True)
    with (PROCESSED/'EXCLUSIONS.tsv').open('a') as metadata:
        metadata.write(line+chr(10))
    log('EXCLUDED %s %s: %s' % (model, what, reason))


# ---------------------------------------------------------------- plan
def plan():
    inv = json.loads(INV.read_text())
    have, size = {}, {}
    for key, docs in inv.items():
        exp, table, var = key.split('.')
        for d in docs:
            m, g, mem = d['source_id'][0], d['grid_label'][0], d['member_id'][0]
            have.setdefault((exp, table, var), {}).setdefault(m, {}).setdefault(g, set()).add(mem)
            size[(exp, table, var, m, g, mem)] = max(size.get((exp, table, var, m, g, mem), 0), d.get('size') or 0)

    def mem(exp, table, var, m, g):
        return have.get((exp, table, var), {}).get(m, {}).get(g, set())
    P = {'design_sha256': DESIGN_SHA, 'inventory_sha256': digest(INV), 'script_sha256': SCRIPT_SHA, 'models': {}, 'excluded': dict(EXCLUDED)}
    total = 0.
    for m in MODELS:
        if m in EXCLUDED:
            continue
        grids = sorted(have[('piControl', 'Lmon', 'nbp')].get(m, {}), key=lambda g: (g != 'gn', g))
        grid = next((g for g in grids if mem('piControl', 'Lmon', 'nbp', m, g) & mem('piControl', 'Amon', 'ts', m, g)), None)
        if grid is None:
            P['excluded'][m] = 'no piControl member with both nbp and ts'
            continue
        pc = min(mem('piControl', 'Lmon', 'nbp', m, grid) & mem('piControl', 'Amon', 'ts', m, grid), key=mkey)
        hist = sorted(mem('historical', 'Lmon', 'nbp', m, grid) & mem('historical', 'Amon', 'ts', m, grid), key=mkey)[:5]
        ds = [('piControl', 'Lmon', 'nbp', pc), ('piControl', 'Amon', 'ts', pc)]
        ds += [('historical', 'Lmon', 'nbp', h) for h in hist]+[('historical', 'Amon', 'ts', h) for h in hist]
        if hist:
            ds += [('historical', 'Amon', v, hist[0]) for v in ('tas', 'pr') if hist[0] in mem('historical', 'Amon', v, m, grid)]
        both = mem('ssp245', 'Amon', 'ts', m, grid) & mem('ssp585', 'Amon', 'ts', m, grid)
        sm = hist[0] if hist and hist[0] in both else (min(both, key=mkey) if both else None)
        note = []
        if sm:
            ds += [('ssp245', 'Amon', 'ts', sm), ('ssp585', 'Amon', 'ts', sm)]
            if sm not in hist:
                if sm in mem('historical', 'Amon', 'ts', m, grid):
                    ds.append(('historical', 'Amon', 'ts', sm))
                else:
                    note.append('no historical ts for the SSP member %s' % sm)
        tos = []
        if m in S5 and hist:
            tos = [('historical', 'Omon', 'tos', hist[0])]
        est = sum(size.get((e, t, v, m, grid, x), 0) for e, t, v, x in ds)/1e9
        total += est
        P['models'][m] = {'grid': grid, 'piControl_member': pc, 'historical_members': hist, 'ssp_member': sm, 'notes': note,
                          'datasets': [list(x) for x in ds], 'datasets_ocean_grid': [list(x) for x in tos], 'estimate_GB': round(est, 2)}
        print('%-16s grid %-3s piC %-10s hist %d  ssp %-10s %5.1f GB %s' % (m, grid, pc, len(hist), sm or '-', est, '; '.join(note)))
    P['estimate_GB_without_tos'] = round(total, 1)
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK/'plan.json').write_text(json.dumps(P, indent=1))
    print('models', len(P['models']), 'excluded', P['excluded'], 'estimate GB (without S5 tos)', round(total, 1))


# ---------------------------------------------------------------- ESGF file lists and download
def files_of(model, exp, table, var, member, grid):
    """{title: [node records, DKRZ first]} for the newest dataset version held by a DKRZ or CEDA data node; also the number of
    file records on other nodes (for the exclusion reason)."""
    params = {'type': 'File', 'source_id': model, 'experiment_id': exp, 'table_id': table, 'variable_id': var, 'member_id': member,
              'limit': 1000, 'fields': 'title,size,checksum,checksum_type,url,data_node,dataset_id'}
    if grid:
        params['grid_label'] = grid
    docs = esgf(params)['docs']
    recs, other = [], 0
    for d in docs:
        node = d.get('data_node', '')
        nk = next((k for k, s in NODES if node.endswith(s)), None)
        urls = [u.split('|')[0] for u in d.get('url', []) if u.endswith('|HTTPServer')]
        if nk is None or not urls:
            other += 1
            continue
        dsid = d['dataset_id'].split('|')[0]
        recs.append({'title': d['title'], 'node': nk, 'host': node, 'version': dsid.rsplit('.', 1)[-1], 'grid': dsid.split('.')[-2],
                     'url': urls[0], 'size': int(d['size']), 'checksum': (d.get('checksum') or [None])[0],
                     'ctype': (d.get('checksum_type') or [None])[0], 'dataset_id': dsid})
    if not recs:
        return {}, other
    grids = sorted({r['grid'] for r in recs}, key=lambda g: (g != 'gn', g))
    recs = [r for r in recs if r['grid'] == grids[0]]
    ver = max(r['version'] for r in recs)
    out = {}
    for r in recs:
        if r['version'] == ver:
            out.setdefault(r['title'], []).append(r)
    order = [k for k, _ in NODES]
    return {t: sorted(v, key=lambda r: order.index(r['node'])) for t, v in sorted(out.items())}, other


def fetch(entries, tag):
    """Download one file: DKRZ record first, then CEDA; 3 attempts each (curl resume); size and ESGF checksum must match.
    HTTP 403 stops at once (no bypass through the other node). Returns (path, record)."""
    for e in entries:
        if not e['checksum'] or (e['ctype'] or '').lower() not in ('sha256', 'md5'):
            log('%s: no usable ESGF checksum at %s' % (tag, e['host']))
            continue
        while shutil.disk_usage(WORK).free < e['size']+5e9:
            log('%s: waiting for disk space' % tag)
            time.sleep(300)
        d = DL/uuid.uuid4().hex
        d.mkdir(parents=True)
        p = d/'f.nc'
        for attempt in range(3):
            r = subprocess.run(['curl', '-sS', '-L', '-f', '-C', '-', '--max-time', str(int(max(900, e['size']/2e5))), '-o', str(p),
                                '-w', '%{http_code}', e['url']], capture_output=True, text=True)
            code = r.stdout.strip()[-3:]
            if code == '403':
                shutil.rmtree(d, ignore_errors=True)
                raise Excl('HTTP 403 at %s for %s' % (e['host'], e['title']))
            if r.returncode == 0 and p.exists() and p.stat().st_size == e['size']:
                if digest(p, e['ctype'].lower()) == e['checksum'].lower():
                    return p, e
                log('%s: checksum mismatch at %s (attempt %d)' % (tag, e['host'], attempt+1))
                p.unlink()
            else:
                log('%s: attempt %d at %s rc %d http %s size %s %s' % (tag, attempt+1, e['host'], r.returncode, code,
                                                                       p.stat().st_size if p.exists() else 0, r.stderr.strip()[:150]))
            time.sleep(30)
        shutil.rmtree(d, ignore_errors=True)
    raise Excl('%s: failed on DKRZ and CEDA' % tag)


# ---------------------------------------------------------------- grids and reductions
def transcom():
    with netCDF4.Dataset(WEIGHTS) as f:
        return np.array([np.asarray(f.variables['R%02d' % k][0], float) for k in range(1, 12)])   # (11, 46, 72), south to north


def region_of(lat, lon, W):
    """TransCom land region (0..10) whose 4x5 weight at the cell centre is >= 0.5, else -1 (as repay_biomass.region_of)."""
    jj = np.clip(np.searchsorted(LAT45, lat, side='right')-1, 0, 45)
    lon = np.where(lon > 180., lon-360., lon)
    lon2 = np.where(lon >= 177.5, lon-360., lon)
    ii = np.clip(np.searchsorted(LON45, lon2, side='right')-1, 0, 71)
    w = W[:, jj, ii]
    return np.where(w.max(axis=0) >= 0.5, w.argmax(axis=0), -1)


def latlon(ds, shape):
    """Cell-centre latitude and longitude arrays of the spatial shape (1-D axes meshed, or 2-D curvilinear)."""
    names = {getattr(v, 'standard_name', ''): k for k, v in ds.variables.items()}
    la, lo = ds.variables[names['latitude']][:], ds.variables[names['longitude']][:]
    la, lo = np.asarray(la, float), np.asarray(lo, float)
    if la.ndim == 1:
        la, lo = np.meshgrid(la, lo, indexing='ij')
    assert la.shape == tuple(shape), (la.shape, shape)
    return la, lo


def months_of(ds):
    """Month index (year*12 + month - 1) and length in seconds of every time step, from the time bounds (or calendar months)."""
    t = ds.variables['time']
    cal = getattr(t, 'calendar', 'standard')
    bn = getattr(t, 'bounds', None)
    if bn and bn in ds.variables:
        b = np.asarray(ds.variables[bn][:], float)
        d0, d1 = cftime.num2date(b[:, 0], t.units, cal), cftime.num2date(b[:, 1], t.units, cal)
        mid = cftime.num2date((b[:, 0]+b[:, 1])/2., t.units, cal)
        secs = np.array([(y-x).total_seconds() for x, y in zip(d0, d1)])
    else:
        mid = cftime.num2date(np.asarray(t[:], float), t.units, cal)
        secs = np.array([(cftime.datetime(d.year+(d.month == 12), d.month % 12+1, 1, calendar=cal) -
                          cftime.datetime(d.year, d.month, 1, calendar=cal)).total_seconds() for d in mid])
    idx = np.array([d.year*12+d.month-1 for d in mid], dtype=np.int64)
    assert np.all((secs > 27*86400) & (secs < 32*86400)), 'not monthly'
    return idx, secs, cal


def fx_file(model, table, var, grid):
    """Download one fixed field of the model and grid from any experiment (piControl, historical, then others; lowest member)."""
    params = {'type': 'File', 'source_id': model, 'table_id': table, 'variable_id': var, 'limit': 500,
              'fields': 'title,size,checksum,checksum_type,url,data_node,dataset_id'}
    if grid:
        params['grid_label'] = grid
    cand = {}
    for d in esgf(params)['docs']:
        node = d.get('data_node', '')
        nk = next((k for k, s in NODES if node.endswith(s)), None)
        urls = [u.split('|')[0] for u in d.get('url', []) if u.endswith('|HTTPServer')]
        if nk is None or not urls:
            continue
        p = d['dataset_id'].split('|')[0].split('.')
        exp, member, ver = p[4], p[5], p[-1]
        rank = ({'piControl': 0, 'historical': 1}.get(exp, 2), exp, mkey(member), ver)
        cand.setdefault(rank, []).append({'title': d['title'], 'node': nk, 'host': node, 'url': urls[0], 'size': int(d['size']),
                                          'checksum': (d.get('checksum') or [None])[0], 'ctype': (d.get('checksum_type') or [None])[0],
                                          'dataset_id': '.'.join(p)})
    if not cand:
        raise Excl('no %s %s on DKRZ or CEDA' % (table, var))
    top = min(r[:3] for r in cand)                                          # preferred experiment and member,
    best = cand[max((r for r in cand if r[:3] == top), key=lambda r: r[3])]   # then the newest version
    order = [k for k, _ in NODES]
    path, rec = fetch(sorted(best, key=lambda r: order.index(r['node'])), '%s %s %s' % (model, table, var))
    with netCDF4.Dataset(path) as ds:
        v = ds.variables[var]
        arr = np.asarray(np.ma.filled(v[:].astype('f8'), np.nan))
        la, lo = latlon(ds, arr.shape)
        units = getattr(v, 'units', '')
    info = dict(rec, sha256=digest(path))
    shutil.rmtree(path.parent, ignore_errors=True)
    return arr, la, lo, units, info


def fx_load(model, grid, ocean=False):
    """Fixed fields of a model grid, cached in cmip6_work/fx and copied to: areacella, sftlf (%), cell centres and the TransCom
    region index of every cell (atmosphere grid); or areacello and cell centres (ocean grid)."""
    name = '%s_%s_%s.npz' % (model, 'ocean' if ocean else 'atm', grid or 'any')
    f = FXD/name
    if not f.exists():
        FXD.mkdir(parents=True, exist_ok=True)
        if ocean:
            area, la, lo, u, i1 = fx_file(model, 'Ofx', 'areacello', grid)
            meta = {'areacello': i1, 'units': u}
            np.savez(f, area=area, lat=la, lon=lo, meta=json.dumps(meta))
        else:
            area, la, lo, u1, i1 = fx_file(model, 'fx', 'areacella', grid)
            frac, la2, lo2, u2, i2 = fx_file(model, 'fx', 'sftlf', grid)
            assert np.allclose(la, la2) and np.allclose(lo, lo2), 'areacella and sftlf grids differ'
            frac = np.where(np.isfinite(frac), frac, 0.)
            reg = region_of(la, lo, transcom())
            meta = {'areacella': i1, 'sftlf': i2, 'units': [u1, u2], 'land_area_m2': float(np.nansum(area*frac/100.))}
            np.savez(f, area=area, sftlf=frac, lat=la, lon=lo, region=reg.astype(np.int8), meta=json.dumps(meta))
        relay(f, '%s/fx_%s' % (model, name))
        log('fx %s ready: %s' % (name, json.loads(str(np.load(f)['meta'])).get('land_area_m2', '')))
    z = np.load(f)
    return {k: z[k] for k in z.files}


def relay(path, rel):
    """Copy a finished npz to analysis workstation processed/cmip6_asym/<rel> and add its sha256 to SHA256SUMS there."""
    h = digest(path)
    dest = PROCESSED / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(path, dest)
    assert hashlib.sha256(dest.read_bytes()).hexdigest() == h, dest
    with (PROCESSED/'SHA256SUMS').open('a') as sums:
        sums.write(f'{h}  {rel}'+chr(10))
    return h


def reduce_file(path, var, fx, tag):
    """Monthly series of one file. nbp: global and tropical land sums (PgC per month); ts, tos: Nino-3.4 mean (5S-5N, 170W-120W;
    ts over cells with sftlf = 0); tas, pr: mean over the four tropical TransCom regions weighted by area x land fraction."""
    with netCDF4.Dataset(path) as ds:
        v = ds.variables[var]
        units = getattr(v, 'units', '')
        if units != UNITS[var]:
            raise Excl('%s: units %r, expected %r' % (tag, units, UNITS[var]))
        idx, secs, cal = months_of(ds)
        la, lo = latlon(ds, v.shape[1:])
        if not (np.allclose(la, fx['lat']) and np.allclose(lo % 360., fx['lon'] % 360.)):
            raise Excl('%s: grid differs from the fixed fields' % tag)
        box = (la >= -5.) & (la <= 5.) & (lo % 360. >= 190.) & (lo % 360. <= 240.)
        if var == 'nbp':
            w = fx['area']*fx['sftlf']/100.
            ws = {'global_land_PgC': w, 'tropical_land_PgC': w*np.isin(fx['region'], TROP)}
        elif var == 'ts':
            ws = {'nino34_K': fx['area']*(box & (fx['sftlf'] == 0.))}
        elif var == 'tos':
            ws = {'nino34_tos_degC': fx['area']*box}
        else:
            ws = {'trop_land_%s' % var: fx['area']*fx['sftlf']/100.*np.isin(fx['region'], TROP)}
        for k, wk in ws.items():
            if not np.nansum(wk) > 0:
                raise Excl('%s: no cells for %s' % (tag, k))
        ws = {k: np.where(np.isfinite(wk), wk, 0.) for k, wk in ws.items()}
        first = next(iter(ws))
        n = v.shape[0]
        out = {k: np.zeros(n) for k in ws}
        bad = np.zeros(n, dtype=np.int64)                         # weighted cells without a finite value (first series)
        for i0 in range(0, n, 120):
            a = np.asarray(np.ma.filled(v[i0:i0+120].astype('f8'), np.nan))
            i1 = i0+len(a)
            fin = np.isfinite(a)
            bad[i0:i1] = ((~fin) & (ws[first] > 0)).sum(axis=(1, 2))
            for k, wk in ws.items():
                s = np.where(fin, a, 0.)*wk
                if var == 'nbp':
                    out[k][i0:i1] = s.sum(axis=(1, 2))
                else:
                    out[k][i0:i1] = s.sum(axis=(1, 2))/(fin*wk).sum(axis=(1, 2))
    if var == 'nbp':
        out = {k: x*secs*1e-12 for k, x in out.items()}        # kg m-2 s-1 x m2 x s -> PgC per month
    out['missing_weighted_cells'] = bad
    return idx, secs, cal, units, out


def manifest(m, exp, table, var, member, info):
    line = '\t'.join(str(x) for x in (m, exp, table, var, member, info['title'], info['size'], info['ctype'], info['checksum'],
                                      info['sha256'], info['host'], info['version'], time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())))
    with open(WORK/'MANIFEST_raw.tsv', 'a') as f:
        f.write(line+'\n')
    PROCESSED.mkdir(parents=True, exist_ok=True)
    with (PROCESSED/'MANIFEST_raw.tsv').open('a') as metadata:
        metadata.write(line+chr(10))


def do_dataset(task):
    m, grid, exp, table, var, member = task
    key = '_'.join((m, exp, table, var, member))
    if (OUTD/(key+'.done')).exists() or (OUTD/(key+'.excluded')).exists():
        return key, 'skipped'
    try:
        ocean = table == 'Omon'
        files, other = files_of(m, exp, table, var, member, None if ocean else grid)
        if not files:
            raise Excl('no files on DKRZ or CEDA (%d file records on other nodes)' % other)
        fgrid = next(iter(files.values()))[0]['grid']
        fx = fx_load(m, fgrid if ocean else grid, ocean=ocean)
        pdir = PARTS/key
        pdir.mkdir(parents=True, exist_ok=True)
        for title, entries in files.items():
            part = pdir/(title+'.npz')
            if part.exists():
                continue
            tag = '%s %s' % (key, title)
            path, rec = fetch(entries, tag)
            info = dict(rec, sha256=digest(path))
            idx, secs, cal, units, ser = reduce_file(path, var, fx, tag)
            info.update(calendar=cal, units=units, n_months=int(len(idx)))
            np.savez(part, months=idx, secs=secs, info=json.dumps(info), **ser)
            shutil.rmtree(path.parent, ignore_errors=True)
            manifest(m, exp, table, var, member, info)
            log('%s ok: %d months, %.0f MB from %s' % (tag, len(idx), rec['size']/1e6, rec['host']))
        zs = [np.load(pdir/(t+'.npz')) for t in files]
        months = np.concatenate([z['months'] for z in zs])
        order = np.argsort(months, kind='stable')
        months = months[order]
        if len(np.unique(months)) != len(months):
            raise Excl('%s: duplicate months across files' % key)
        names = [k for k in zs[0].files if k not in ('months', 'info')]
        series = {k: np.concatenate([z[k] for z in zs])[order] for k in names}
        meta = {'model': m, 'experiment': exp, 'table': table, 'variable': var, 'member': member, 'grid': fgrid,
                'files': [json.loads(str(z['info'])) for z in zs], 'fixed_fields': json.loads(str(fx['meta'])),
                'gaps': int((np.diff(months) != 1).sum()), 'first_month': int(months[0]), 'last_month': int(months[-1]),
                'design_sha256': DESIGN_SHA, 'script_sha256': SCRIPT_SHA}
        out = OUTD/m/(key+'.npz')
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez(out, months=months, meta=json.dumps(meta), **series)
        h = relay(out, '%s/%s.npz' % (m, key))
        (OUTD/(key+'.done')).write_text(h+'\n')
        shutil.rmtree(pdir, ignore_errors=True)
        log('DATASET %s complete: %d months (%d-%02d to %d-%02d), gaps %d, sha256 %s' % (
            key, len(months), months[0]//12, months[0] % 12+1, months[-1]//12, months[-1] % 12+1, meta['gaps'], h[:12]))
        return key, 'ok'
    except Excl as e:
        exclude(m, key, str(e))
        (OUTD/(key+'.excluded')).parent.mkdir(parents=True, exist_ok=True)
        (OUTD/(key+'.excluded')).write_text(str(e)+'\n')
        return key, 'excluded'
    except Exception as e:                                       # left for a rerun; not an exclusion
        log('ERROR %s: %r' % (key, e))
        return key, 'error'


def run(workers, only):
    plan_file = WORK/'plan.json'
    if not plan_file.is_file():
        plan_file = EC/'inputs/cmip6_asym/plan.json'
    P = json.loads(plan_file.read_text())
    assert P['design_sha256'] == DESIGN_SHA
    if digest(plan_file) != '2393e51a5304e7d461d4f2c8bfcf788708c9115fdc4286f0ab81f58d47a712d1':
        assert INV.is_file() and P['inventory_sha256'] == digest(INV)
    tasks = []
    for m, d in P['models'].items():
        if only and m not in only:
            continue
        try:
            fx_load(m, d['grid'])                                # fixed fields first, one model at a time
        except Excl as e:
            exclude(m, 'fixed fields', str(e))
            continue
        except Exception as e:
            log('ERROR fx %s: %r' % (m, e))
            continue
        tasks += [(m, d['grid'], *x) for x in d['datasets']+d['datasets_ocean_grid']]
    log('RUN start: %d datasets, %d workers, script %s' % (len(tasks), workers, SCRIPT_SHA[:12]))
    with Pool(workers) as pool:
        res = pool.map(do_dataset, tasks, chunksize=1)
    count = {}
    for _, s in res:
        count[s] = count.get(s, 0)+1
    log('RUN end: %s' % json.dumps(count))
    print(json.dumps(count))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['plan', 'run'])
    ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--only', nargs='*', default=None)
    a = ap.parse_args()
    for d in (DL, PARTS, FXD, OUTD):
        d.mkdir(parents=True, exist_ok=True)
    if a.cmd == 'plan':
        plan()
    else:
        assert a.workers <= 2, 'design section 9: at most 2 parallel downloads'
        run(a.workers, a.only)
