"""ESGF metadata inventory for the direction-C design (CMIP6 nbp, ts, tas, pr, fx). Metadata only: dataset sizes, members, data
nodes; no data files are downloaded. Uses curl (urllib had SSL EOF errors through the local proxy). Output esgf_inventory.json"""
from pathlib import Path
import json
import subprocess
import time
from urllib.parse import urlencode

INDEX = 'https://esgf-data.dkrz.de/esg-search/search'
QUERIES = [('piControl', 'Lmon', 'nbp'), ('historical', 'Lmon', 'nbp'), ('piControl', 'Amon', 'ts'), ('historical', 'Amon', 'ts'),
           ('ssp245', 'Amon', 'ts'), ('ssp585', 'Amon', 'ts'), ('historical', 'Amon', 'tas'), ('historical', 'Amon', 'pr'),
           ('piControl', 'fx', 'areacella'), ('piControl', 'fx', 'sftlf')]


def get(params):
    url = INDEX+'?'+urlencode(params)
    for k in range(4):
        r = subprocess.run(['curl', '-sS', '--max-time', '120', url], capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.startswith('{'):
            return json.loads(r.stdout)
        time.sleep(10)
    raise RuntimeError(r.stderr[:300])


out = {}
for exp, table, var in QUERIES:
    docs, off = [], 0
    while True:
        d = get({'project': 'CMIP6', 'experiment_id': exp, 'table_id': table, 'variable_id': var, 'type': 'Dataset', 'latest': 'true',
                 'format': 'application/solr+json', 'limit': 500, 'offset': off,
                 'fields': 'source_id,member_id,size,number_of_files,data_node,replica,grid_label'})
        docs += d['response']['docs']
        off += 500
        if off >= d['response']['numFound']:
            break
        time.sleep(1)
    out['%s.%s.%s' % (exp, table, var)] = docs
    print(exp, table, var, len(docs), 'dataset records', flush=True)
    time.sleep(1)
json.dump(out, open(Path(__file__).with_name('esgf_inventory.json'), 'w'))
