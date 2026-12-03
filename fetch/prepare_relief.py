"""Prepare the original Figure 6 backdrop from a Natural Earth ZIP obtained by the reader."""
import argparse
from pathlib import Path
from zipfile import ZipFile

import rasterio
from PIL import Image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='GRAY_50M_SR_W.zip from Natural Earth')
    parser.add_argument('output', type=Path, help='path of the cropped grayscale PNG')
    args = parser.parse_args()
    with ZipFile(args.archive) as package:
        members = [name for name in package.namelist() if name.lower().endswith('.tif')]
        if len(members) != 1:
            raise ValueError('The Natural Earth archive must contain one grayscale GeoTIFF.')
        with rasterio.MemoryFile(package.read(members[0])) as source, source.open() as dataset:
            pixels = dataset.read(1)
            start = int((90-75)/180*dataset.height)
            stop = int((90+60)/180*dataset.height)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(pixels[start:stop]).save(args.output, optimize=True)


if __name__ == '__main__':
    main()
