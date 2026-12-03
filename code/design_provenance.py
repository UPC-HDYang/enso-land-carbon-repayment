"""Match a verified public protocol to the digest recorded by the original analysis."""
import hashlib
import json
from pathlib import Path

def frozen_hash(path):
    path = Path(path)
    entry = json.loads((path.parent/'design_checksums.json').read_text())[path.name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != entry['public_sha256']:
        raise ValueError(f'Public design file differs from its manifest: {path.name}')
    return entry['frozen_sha256']
