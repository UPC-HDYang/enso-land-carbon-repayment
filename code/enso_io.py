"""Readers for the ENSO-carbon analysis (analysis workstation, Python 3.9 + numpy only). Every reader checks the file against
data/manifest.csv (sha256) before use and returns plain numpy arrays.
"""
import csv
import hashlib
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
from design_provenance import frozen_hash
RAW = ROOT/'data/raw'
MANIFEST = ROOT/'data/manifest.csv'
DOCS = ROOT/'docs'
DESIGN_SHA = 'cc7c0c74e50c38cc75c63fb21a8c48f8bf7ce271f3e32e31a61149cc4df6409a'
ADD1_SHA = '6914e4fa13b438965da75299195d15cf0a2478379be05e1033bec06635404a71'
ADD2_SHA = 'a77857c9e7661017c0010cf9c3023c9b2eeb3049e71327df6d2142779315b1bc'
PGC_PER_PPM = 2.124


def sha(p):
    if Path(p).resolve().parent == DOCS and Path(p).suffix == '.md':
        return frozen_hash(p)
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def manifest():
    out = {}
    with open(MANIFEST) as f:
        for row in csv.reader(f):
            if len(row) >= 4:
                out[(row[0], row[1])] = row[3]
    return out


_MAN = None
USED = {}


def path(ds, name):
    """Path of a manifest file after checking its sha256 (recorded in USED for the output provenance)."""
    global _MAN
    if _MAN is None:
        _MAN = manifest()
    p = RAW/ds/name
    want = _MAN[(ds, name)]
    if str(p) not in USED:
        assert sha(p) == want, '%s changed' % p
        USED[str(p)] = want
    return p


def check_docs():
    assert sha(DOCS/'RESEARCH_DESIGN_20261105.md') == DESIGN_SHA
    assert sha(DOCS/'ADDENDUM_1_ANALYSIS_SPEC_20261105.md') == ADD1_SHA
    assert sha(DOCS/'ADDENDUM_2_PRODUCTS_M3_FORECAST_20261106.md') == ADD2_SHA


def noaa_monthly_gl():
    """NOAA global monthly: decimal year, year, month, average, trend (deseasonalized)."""
    rows = [l.split() for l in open(path('noaa_co2', 'co2_mm_gl.txt')) if l.strip() and not l.startswith('#')]
    a = np.array([[float(x) for x in r[:6]] for r in rows])
    return {'year': a[:, 0].astype(int), 'month': a[:, 1].astype(int), 'decimal': a[:, 2], 'average': a[:, 3], 'trend': a[:, 5]}


def noaa_growth(name='co2_gr_gl.txt'):
    rows = [l.split() for l in open(path('noaa_co2', name)) if l.strip() and not l.startswith('#')]
    return {int(r[0]): float(r[1]) for r in rows}


def oni(name='oni.ascii.txt'):
    """ONI (or RONI) 3-month values assigned to the centre month: dict (year, month) -> anomaly."""
    seas = ['DJF', 'JFM', 'FMA', 'MAM', 'AMJ', 'MJJ', 'JJA', 'JAS', 'ASO', 'SON', 'OND', 'NDJ']
    out = {}
    for l in open(path('enso_indices', name)):
        f = l.split()
        if len(f) < 3 or f[0] not in seas:
            continue
        m = seas.index(f[0])+1   # centre month: DJF -> Jan
        out[(int(f[1]), m)] = float(f[-1])
    return out


def nino34_ersst():
    """CPC ERSSTv5 monthly Nino-3.4 anomaly (1991-2020 base): dict (year, month) -> anomaly."""
    out = {}
    for l in open(path('enso_indices', 'ersst5.nino.mth.91-20.ascii')):
        f = l.split()
        if len(f) == 10 and f[0].isdigit():
            out[(int(f[0]), int(f[1]))] = float(f[9])
    return out


def nino34_weekly_monthly():
    """Monthly means of the CPC weekly OISST Nino-3.4 anomaly: dict (year, month) -> (anomaly, n weeks)."""
    mon = {'JAN': 1, 'FEB': 2, 'MAR': 3, 'APR': 4, 'MAY': 5, 'JUN': 6, 'JUL': 7, 'AUG': 8, 'SEP': 9, 'OCT': 10, 'NOV': 11, 'DEC': 12}
    acc = {}
    for l in open(path('enso_indices', 'wksst9120.for')):
        m = re.match(r'\s*(\d\d)([A-Z]{3})(\d{4})\s+(.*)', l)
        if not m:
            continue
        vals = re.findall(r'-?\d+\.\d', m.group(4))
        key = (int(m.group(3)), mon[m.group(2)])
        acc.setdefault(key, []).append(float(vals[5]))   # Nino34 SSTA is the 6th number
    return {k: (float(np.mean(v)), len(v)) for k, v in acc.items()}


def xlsx_sheet(p, sheet_name):
    """Cells of one sheet of an .xlsx file as a list of rows (strings or floats), standard library only."""
    ns = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    rel = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
    with zipfile.ZipFile(p) as z:
        shared = []
        if 'xl/sharedStrings.xml' in z.namelist():
            for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', ns):
                shared.append(''.join(t.text or '' for t in si.iter('{%s}t' % ns['m'])))
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        rid = [s.get(rel) for s in wb.find('m:sheets', ns) if s.get('name') == sheet_name][0]
        rels = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target = [r.get('Target') for r in rels if r.get('Id') == rid][0]
        sheet = ET.fromstring(z.read('xl/'+target.lstrip('/').replace('xl/', '')))
    rows = []
    for r in sheet.find('m:sheetData', ns):
        row = {}
        for c in r:
            ref, t = c.get('r'), c.get('t')
            col = 0
            for ch in re.match(r'([A-Z]+)', ref).group(1):
                col = col*26+ord(ch)-64
            v = c.find('m:v', ns)
            if v is None:
                isv = c.find('m:is', ns)
                val = ''.join(x.text or '' for x in isv.iter('{%s}t' % ns['m'])) if isv is not None else None
            elif t == 's':
                val = shared[int(v.text)]
            elif t in ('str', 'inlineStr'):
                val = v.text
            else:
                try:
                    val = float(v.text)
                except ValueError:
                    val = v.text
            row[col-1] = val
        rows.append([row.get(i) for i in range(max(row)+1)] if row else [])
    return rows


def gcb2025_global():
    """GCB2025 'Global Carbon Budget' sheet: dict column name -> {year: value} (PgC/yr)."""
    rows = xlsx_sheet(path('gcb2025', 'Global_Carbon_Budget_2025_v1.0.xlsx'), 'Global Carbon Budget')
    hi = next(i for i, r in enumerate(rows) if r and r[0] == 'Year')
    hdr = rows[hi]
    out = {h: {} for h in hdr[1:] if h}
    for r in rows[hi+1:]:
        if r and isinstance(r[0], float):
            for h, v in zip(hdr[1:], r[1:]):
                if h and isinstance(v, float):
                    out[h][int(r[0])] = v
    return out
