#!/usr/bin/env python3
"""Regenerate every finite count and compare with the supplied certificate.

This is full verification, not just a checksum or a sum of supplied numbers.
It does not download anything or modify the certificate data.
"""
from pathlib import Path
import gzip
import json
import sys
from counting import compute, sha256


def main():
    if not __debug__:
        raise ValueError('Run without -O: internal consistency checks are required')
    if sys.version_info < (3, 10):
        raise ValueError('Python 3.10 or newer is required')
    root = Path(__file__).resolve().parent
    data = root / 'data'
    manifest = json.loads((data / 'manifest.json').read_text(encoding='ascii'))
    for name, digest in manifest.items():
        if Path(name).name != name or sha256((data / name).read_bytes()) != digest:
            raise ValueError(f'Checksum mismatch: {name}')
    print('Stored data checksums: OK', flush=True)
    regenerated, summary = compute(lambda message: print(message, flush=True))
    if set(manifest) != set(regenerated):
        raise ValueError('The manifest does not list exactly the expected data files')
    for name, content in regenerated.items():
        recorded = (data / name).read_bytes()
        # zlib/Python versions may produce different valid gzip byte streams.
        if name.endswith('.gz'):
            content, recorded = gzip.decompress(content), gzip.decompress(recorded)
        if content != recorded:
            raise ValueError(f'Regenerated data differs: {name}')
        print(f'Verified: {name}', flush=True)
    print(f'PASS: N_G - N_W + N_A = {summary["isometry_classes"]:,}', flush=True)
    print('Scope: the finite counts in the paper\'s isometry-class reduction.', flush=True)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, AssertionError) as error:
        print(f'FAIL: {error}', file=sys.stderr, flush=True)
        sys.exit(1)
