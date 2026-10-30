#!/usr/bin/env python3
"""Additional checks by different finite-counting procedures.

1. Enumerate affine POINT maps, induce their action on hyperplanes viewed as
   16-bit subsets, and use direct Gaussian elimination in F_2^30. This checks
   every one of the 322560 affine maps, independently of the cycle/rank formula
   and the dual-coordinate enumeration used in counting.py.
2. Check selected frame actions against literal enumeration of all 6^6 edge
   assignments and all 55296 cubes in each level-cycle return map.

The full certificate verification remains `python3 verify.py`.
"""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import csv
import gzip
import json
import random
import sys
import time


def rank(vectors, width=30):
    basis = [0] * width
    number = 0
    for value in vectors:
        for j in range(width - 1, -1, -1):
            if value >> j & 1:
                if basis[j]:
                    value ^= basis[j]
                else:
                    basis[j] = value
                    number += 1
                    break
    return number


def dot(a, b):
    return bin(a & b).count('1') % 2


def audit_affine(summary, data):
    hyperplanes = [sum(1 << p for p in range(16) if dot(a, p) == b)
                  for a in range(1, 16) for b in range(2)]
    index = {mask: i for i, mask in enumerate(hyperplanes)}
    members = [[p for p in range(16) if mask >> p & 1] for mask in hyperplanes]
    sign_basis = [sum(1 << h for h, mask in enumerate(hyperplanes) if mask >> p & 1)
                  for p in (0, 1, 2, 4, 8)]
    assert rank(sign_basis) == 5
    translations = [[index[sum(1 << (p ^ t) for p in points)] for points in members]
                    for t in range(16)]
    hist_a, hist_w = Counter(), Counter()
    bits = [1 << i for i in range(30)]
    for columns in permutations(range(1, 16), 4):
        if rank(columns, width=4) != 4:
            continue
        point_map = []
        for p in range(16):
            image = 0
            for j in range(4):
                if p >> j & 1:
                    image ^= columns[j]
            point_map.append(image)
        linear = [index[sum(1 << point_map[p] for p in points)] for points in members]
        preserves_blocks = columns[0] in (1, 2, 3) and columns[1] in (1, 2, 3)
        for translation in translations:
            image = [translation[h] for h in linear]
            columns30 = sign_basis + [bits[i] ^ bits[image[i]] for i in range(30)]
            dimension = 30 - rank(columns30)
            hist_a[dimension] += 1
            if preserves_blocks:
                hist_w[dimension] += 1
    for histogram, name, table in (
        (hist_a, 'affine', 'affine_burnside.csv'),
        (hist_w, 'block_stabilizer', 'block_stabilizer_burnside.csv'),
    ):
        recorded = Counter()
        with (data / table).open(newline='', encoding='ascii') as handle:
            for row in csv.DictReader(handle):
                recorded[int(row['fixed_dimension'])] += int(row['multiplicity'])
        assert histogram == recorded, name
        order = sum(histogram.values())
        numerator = sum(multiplicity * (1 << dim) for dim, multiplicity in histogram.items())
        assert order == summary[name]['order']
        assert numerator == summary[name]['burnside_numerator']
        print(f'Direct-rank audit: {name}: {order} maps, {numerator // order} orbits', flush=True)


def audit_frame(data):
    # Import group data and the main evaluation routines only for comparison.
    # The direct fixed-point evaluations below do not use their formulas.
    from counting import (Gamma, P3, P4, EDGES, cycles, fixed_edges,
                          fixed_cubes)
    gamma = Gamma()
    with (data / 'latin_fixed.csv').open(newline='', encoding='ascii') as handle:
        table = {tuple((int(piece.split(':')[0]), piece.split(':')[1])
                       for piece in row['type'].split(';')): int(row['fixed_cubes'])
                 for row in csv.DictReader(handle)}
    cube_values = [tuple(map(int, line)) for line in
                   gzip.decompress((data / 'latin_cubes.txt.gz').read_bytes()).decode('ascii').splitlines()]
    cubes = [(tuple(4*i+a for i, a in enumerate(c)),
              sum(1 << (4*i+a) for i, a in enumerate(c))) for c in cube_values]
    index3 = {p: i for i, p in enumerate(P3)}
    assignments = tuple(product(range(6), repeat=6))
    rng = random.Random(4320)
    samples = []
    # Include every sigma and every coordinate cycle type, not just generic
    # samples whose fixed-point count is usually zero.
    betas = [(0,1,2,3), (1,0,2,3), (1,0,3,2), (1,2,0,3), (1,2,3,0)]
    for sigma in P3:
        for beta in betas:
            samples.append((sigma, beta, [rng.choice(gamma.fibers[sigma]) for _ in range(4)]))
    samples.append(((0,1,2), (0,1,2,3), [gamma.identity]*4))
    # Structured samples in every fiber give additional nonzero cases.
    for sigma in P3:
        q = gamma.fibers[sigma][0]
        samples.append((sigma, (0,1,2,3), [q]*4))

    for sample_index, (sigma, beta, local) in enumerate(samples):
        # Build the map on edge labels by the defining compatibility relation,
        # rather than composing permutations or counting edge cycles.
        changes = []
        for u, v in EDGES:
            dest = tuple(sorted((beta[u], beta[v])))
            lookup = []
            for p in P3:
                pairs = [(gamma.delta[local[u]][r], gamma.delta[local[v]][p[r]])
                         for r in range(3)]
                if beta[u] > beta[v]:
                    pairs = [(b, a) for a, b in pairs]
                value = tuple(dict(pairs)[r] for r in range(3))
                lookup.append(index3[value])
            changes.append((EDGES.index(dest), lookup))
        direct_edges = 0
        for assignment in assignments:
            for edge, (dest, lookup) in enumerate(changes):
                if assignment[dest] != lookup[assignment[edge]]:
                    break
            else:
                direct_edges += 1
        assert direct_edges == fixed_edges(beta, local, gamma)

        # Construct return maps on the 256 words by following each word through
        # the actual action. No wreath-product conjugacy classification is used.
        direct_cubes = 1
        for level_cycle in cycles(sigma):
            r0 = level_cycle[0]
            targets = []
            for w in range(256):
                labels = [(w >> (6-2*u)) & 3 for u in range(4)]
                r = r0
                for _ in level_cycle:
                    transformed = [0]*4
                    for u in range(4):
                        transformed[beta[u]] = gamma.axes[local[u]][r][labels[u]]
                    labels = transformed
                    r = sigma[r]
                assert r == r0
                targets.append(1 << sum(labels[u] << (6-2*u) for u in range(4)))
            count = 0
            for words, mask in cubes:
                for w in words:
                    if not mask & targets[w]:
                        break
                else:
                    count += 1
            direct_cubes *= count
        assert direct_cubes == fixed_cubes(beta, local, sigma, gamma, table)[0]
    print(f'Direct frame-action audit: {len(samples)} actions; all fixed-point counts agree', flush=True)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise RuntimeError('Use Python 3.10 or newer, without -O')
    started = time.monotonic()
    data = Path(__file__).resolve().parent / 'data'
    summary = json.loads((data / 'summary.json').read_text(encoding='ascii'))
    audit_affine(summary, data)
    audit_frame(data)
    print(f'AUDIT PASS ({time.monotonic()-started:.1f} seconds)', flush=True)


if __name__ == '__main__':
    main()
