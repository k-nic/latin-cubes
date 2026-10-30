#!/usr/bin/env python3
"""Rebuild the certificate data from the definitions (no external inputs)."""
from pathlib import Path
import sys
from counting import compute, json_bytes, sha256


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise RuntimeError('Use Python 3.10 or newer, without -O')
    root = Path(__file__).resolve().parent
    files, summary = compute(lambda message: print(message, flush=True))
    data = root / 'data'
    data.mkdir(exist_ok=True)
    for name, contents in files.items():
        (data / name).write_bytes(contents)
    manifest = {name: sha256(contents) for name, contents in sorted(files.items())}
    (data / 'manifest.json').write_bytes(json_bytes(manifest))
    print(f'Wrote {len(files)} data files. Isometry classes: {summary["isometry_classes"]}', flush=True)


if __name__ == '__main__':
    main()
