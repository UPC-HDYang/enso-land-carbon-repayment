"""Read locally obtained NOAA inputs for Figures 3 and 4."""
import hashlib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
NOAA = ROOT/'data/raw/enso_indices'
CPC = 'https://www.cpc.ncep.noaa.gov/data/indices/'


def checked(name, expected):
    source = NOAA/name
    if not source.is_file():
        raise FileNotFoundError(f'Obtain {CPC}{name} and save it at {source}. See INPUTS.tsv for the study snapshot.')
    if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
        raise ValueError(f'{name} differs from the original study snapshot; see INPUTS.tsv.')
    return source


def verify_oni():
    return checked('oni.ascii.txt', '118c563331335c8649cdc2677e6be7ae89d1259d901345fcddbc2857af280f7f')


def annual_nino34(years):
    source = checked('ersst5.nino.mth.91-20.ascii', 'bedcd0683c07f7ccb2ae358a90cb39d57413dcc8881027e0c30a1811f6d58012')
    monthly = {}
    for line in source.read_text().splitlines():
        fields = line.split()
        if len(fields) == 10 and fields[0].isdigit():
            monthly[int(fields[0]), int(fields[1])] = float(fields[9])
    return [float(np.mean([monthly[year-1+(month>12), (month-1)%12+1] for month in range(8,20)]))
            for year in years]
