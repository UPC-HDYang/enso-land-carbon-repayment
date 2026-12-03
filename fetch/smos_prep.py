#!/usr/bin/env python3
"""Acquire annual SMOS-IB archives directly from Zenodo and reduce them locally.

The processing checks the archive digest, extracts daily fields, applies the documented quality
filter, and retains an annual mean only for cells with at least 60 valid days. The monthly and
annual data stay in the local working tree. Usage: python smos_prep.py YEAR [YEAR ...].
"""
import concurrent.futures as cf
import datetime as dt
import glob
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import netCDF4 as nc

REC = '17647385'
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/'data/raw/smos_ib'
PROC = ROOT/'processed/smos_ib'
MANIFEST = ROOT/'data/manifest.csv'
STAGE = ROOT/'fetch/smos_work'
LOG = os.path.join(STAGE, 'smos_prep.log')
MIN_DAYS, RMSE_MAX = 60, 8.0


def log(msg):
    with open(LOG, 'a') as f:
        f.write('%s %s\n' % (dt.datetime.now().strftime('%Y-%m-%dT%H:%M:%S'), msg))


def digest(p, algo):
    h = hashlib.new(algo)
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def relay(local, remote_dir, name):
    sha = digest(local, 'sha256')
    remote_dir.mkdir(parents=True, exist_ok=True)
    dest = remote_dir / name
    staged = dest.with_name(name+'.part')
    shutil.copyfile(local, staged)
    assert digest(staged, 'sha256') == sha
    staged.replace(dest)
    return sha


def year(y, files):
    meta = files['%d.rar' % y]
    url = 'https://zenodo.org/records/%s/files/%d.rar?download=1' % (REC, y)
    rar = os.path.join(STAGE, '%d.rar' % y)
    for attempt in range(40):
        r = subprocess.run(['curl', '-sS', '-L', '-C', '-', '--max-time', '7200', '-o', rar, url], capture_output=True, text=True)
        if os.path.exists(rar) and os.path.getsize(rar) == meta['size'] and digest(rar, 'md5') == meta['md5']:
            break
        log('%d attempt %d size %s rc %d %s' % (y, attempt+1, os.path.getsize(rar) if os.path.exists(rar) else None, r.returncode,
                                              r.stderr.strip()[:200]))
        if os.path.exists(rar) and os.path.getsize(rar) >= meta['size']:
            os.remove(rar)
        time.sleep(30)
    else:
        raise RuntimeError('download failed %d' % y)
    sha = relay(rar, RAW, '%d.rar' % y)
    line = 'smos_ib,%d.rar,%d,%s,%s,%s' % (y, meta['size'], sha, url, dt.datetime.utcnow().strftime('%Y-%m-%dT%H:%M:%SZ'))
    with MANIFEST.open('a') as stream:
        stream.write(line+chr(10))
    xd = os.path.join(STAGE, 'x%d' % y)
    os.makedirs(xd, exist_ok=True)
    subprocess.run(['bsdtar', '-xf', rar, '-C', xd], check=True)
    days = sorted(glob.glob(os.path.join(xd, '**', 'IB_SM_*.nc'), recursive=True))
    s = n = lat = lon = None
    dates = []
    for p in days:
        with nc.Dataset(p) as d:
            if lat is None:
                lat, lon = np.asarray(d['lat'][:], float), np.asarray(d['lon'][:], float)
                s, n = np.zeros((len(lat), len(lon))), np.zeros((len(lat), len(lon)), np.int32)
            v = np.ma.filled(d['Optical_Thickness_Nad'][:].astype(float), np.nan)
            f = np.ma.filled(d['Scene_Flags'][:].astype(float), np.nan)
            r = np.ma.filled(d['RMSE'][:].astype(float), np.nan)
        ok = np.isfinite(v) & (v >= 0) & (f == 0) & np.isfinite(r) & (r <= RMSE_MAX)
        s[ok] += v[ok]
        n[ok] += 1
        dates.append(os.path.basename(p)[13:21])
    assert len(set(d[:4] for d in dates)) == 1 and dates[0][:4] == str(y), (y, dates[:2])
    mean = np.where(n >= MIN_DAYS, s/np.maximum(n, 1), np.nan).astype(np.float32)
    npz = os.path.join(STAGE, 'smos_ib_annual_%d.npz' % y)
    np.savez(npz, mean=mean, count=n.astype(np.int16), lat=lat, lon=lon, n_files=len(days), dates=np.array(dates))
    sha2 = relay(npz, PROC, os.path.basename(npz))
    with (PROC/'SHA256SUMS').open('a') as stream:
        stream.write(f'{sha2}  {os.path.basename(npz)}'+chr(10))
    shutil.rmtree(xd)
    os.remove(rar)
    os.remove(npz)
    log('%d done: %d daily files, %d cells with mean, rar %s, npz %s' % (y, len(days), int(np.isfinite(mean).sum()), sha[:12], sha2[:12]))
    return y


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    workers = int(sys.argv[sys.argv.index('--workers')+1]) if '--workers' in sys.argv else 1
    years = [int(a) for a in args if a.isdigit() and len(a) == 4]
    os.makedirs(STAGE, exist_ok=True)
    for attempt in range(10):
        r = subprocess.run(['curl', '-sS', '--max-time', '60', 'https://zenodo.org/api/records/%s' % REC], capture_output=True, text=True)
        try:
            rec = json.loads(r.stdout)
            break
        except ValueError:
            time.sleep(20)
    else:
        raise RuntimeError('Zenodo API unreachable')
    files = {f['key']: {'size': f['size'], 'md5': f['checksum'].split(':')[1]} for f in rec['files']}
    log('start %s, script sha256 %s' % (years, digest(os.path.abspath(__file__), 'sha256')))
    with cf.ThreadPoolExecutor(workers) as ex:
        for fut in cf.as_completed([ex.submit(year, y, files) for y in years]):
            try:
                print('done', fut.result(), flush=True)
            except Exception as e:  # noqa: BLE001
                log('FAILED %r' % e)
                print('FAILED', e, flush=True)


if __name__ == '__main__':
    main()
