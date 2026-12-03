"""Verify the distributed files, or a directory of regenerated figure PDFs."""
import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--figures', type=Path, help='directory containing the 13 plot PDFs')
    parser.add_argument('--offline', action='store_true', help='verify the ten PDFs generated without provider downloads')
    args = parser.parse_args()
    if args.offline and not args.figures:
        parser.error('--offline requires --figures')
    directory = args.figures if args.figures else ROOT
    manifest = ROOT / ('expected_figure_pdfs.sha256' if args.figures else 'SHA256SUMS')
    errors = []
    total = 0
    for line in manifest.read_text().splitlines():
        expected, name = line.split('  ', 1)
        if args.offline and name.startswith(('fig3_', 'fig4_', 'fig6_')):
            continue
        path = directory / name
        total += 1
        if not path.is_file() or sha256(path) != expected:
            errors.append(name)
    if errors:
        raise SystemExit('Missing or different files\n' + '\n'.join(errors))
    print(f'Verified {total} files.')


if __name__ == '__main__':
    main()
