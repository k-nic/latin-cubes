"""Exact finite counts for the Latin-cube construction in dimension 16.

Python 3.10+, standard library only. Permutations are tuples of images, and
compose(p, q) means p after q. All counts use Python's arbitrary-size integers.
The mathematical reductions implemented here are explained in METHOD.md.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import prod
import csv
import gzip
import hashlib
import io
import json
import time


def compose(p, q):
    return tuple(p[x] for x in q)


def inverse(p):
    out = [0] * len(p)
    for i, j in enumerate(p):
        out[j] = i
    return tuple(out)


def cycles(p):
    unseen = set(range(len(p)))
    out = []
    while unseen:
        start = min(unseen)
        cycle, i = [], start
        while i in unseen:
            unseen.remove(i)
            cycle.append(i)
            i = p[i]
        assert i == start
        out.append(tuple(cycle))
    return out


def power(p, n):
    result = tuple(range(len(p)))
    for _ in range(n):
        result = compose(p, result)
    return result


def cycle_type(p):
    return ''.join(map(str, sorted(map(len, cycles(p)), reverse=True)))


def parity(p):
    return sum(p[i] > p[j] for i in range(len(p))
               for j in range(i + 1, len(p))) % 2


def representative(parts):
    out = list(range(sum(parts)))
    offset = 0
    for length in parts:
        for j in range(length):
            out[offset + j] = offset + (j + 1) % length
        offset += length
    return tuple(out)


P4 = tuple(permutations(range(4)))
P3 = tuple(permutations(range(3)))
ID4 = tuple(range(4))
ID3 = tuple(range(3))
TYPES4 = ('1111', '211', '22', '31', '4')
REP4 = {t: representative(tuple(map(int, t))) for t in TYPES4}
EDGES = tuple((u, v) for u in range(4) for v in range(u + 1, 4))


def latin_cubes():
    """Enumerate all Latin squares, then all ordered disjoint square layers.

    Four pairwise pointwise-disjoint Latin squares are exactly the four layers
    of a Latin cube. Enumerating 4-cliques and their 24 orderings is exhaustive
    and duplicate-free; it uses no pre-existing classification of Latin cubes.
    """
    squares = []
    row_used, col_used, square = [0] * 4, [0] * 4, [0] * 16

    def extend(cell):
        if cell == 16:
            squares.append(tuple(square))
            return
        r, c = divmod(cell, 4)
        free = 15 & ~(row_used[r] | col_used[c])
        while free:
            bit = free & -free
            free ^= bit
            square[cell] = bit.bit_length() - 1
            row_used[r] |= bit
            col_used[c] |= bit
            extend(cell + 1)
            row_used[r] ^= bit
            col_used[c] ^= bit

    extend(0)
    assert len(squares) == 576
    masks = [sum(1 << (4 * i + a) for i, a in enumerate(s)) for s in squares]
    adj = [0] * len(squares)
    for i, a in enumerate(masks):
        for j in range(i + 1, len(masks)):
            if not a & masks[j]:
                adj[i] |= 1 << j
                adj[j] |= 1 << i

    cubes = []
    cliques = 0
    for i in range(len(squares)):
        js = adj[i] >> (i + 1) << (i + 1)
        while js:
            bit = js & -js
            js ^= bit
            j = bit.bit_length() - 1
            ks = js & adj[j]
            while ks:
                bit = ks & -ks
                ks ^= bit
                k = bit.bit_length() - 1
                ls = ks & adj[k]
                while ls:
                    bit = ls & -ls
                    ls ^= bit
                    ell = bit.bit_length() - 1
                    cliques += 1
                    for order in P4:
                        layers = (i, j, k, ell)
                        cubes.append(tuple(a for u in order for a in squares[layers[u]]))
    cubes.sort()
    assert cliques == 2304 and len(cubes) == 55296
    assert len(set(cubes)) == len(cubes)
    words = [tuple(4 * i + a for i, a in enumerate(c)) for c in cubes]
    masks = [sum(1 << w for w in word) for word in words]
    return cubes, tuple(zip(words, masks))


def wreath_key(beta, labels):
    """Conjugacy invariant in S4 wr S4: block-cycle length and product type."""
    key = []
    for cycle in cycles(beta):
        p = ID4
        for u in cycle:
            p = compose(labels[u], p)
        key.append((len(cycle), cycle_type(p)))
    return tuple(sorted(key))


def key_text(key):
    return ';'.join(f'{length}:{kind}' for length, kind in key)


def latin_fixed_table(cubes):
    # These are all colored partitions of 4, hence all conjugacy classes of
    # S4 wr S4. The full group preserves the set of Latin cubes.
    colors = [(length, kind) for length in range(1, 5) for kind in TYPES4]
    keys = sorted(key for size in range(1, 5)
                  for key in combinations_with_replacement(colors, size)
                  if sum(length for length, _ in key) == 4)
    assert len(keys) == 190
    decoded = [((w >> 6) & 3, (w >> 4) & 3, (w >> 2) & 3, w & 3)
               for w in range(256)]
    table = {}
    for key in keys:
        beta, labels, offset = list(ID4), [ID4] * 4, 0
        for length, kind in key:
            for j in range(length):
                beta[offset + j] = offset + (j + 1) % length
            labels[offset + length - 1] = REP4[kind]
            offset += length
        target = []
        for word in decoded:
            image = [0] * 4
            for u in range(4):
                image[beta[u]] = labels[u][word[u]]
            target.append(1 << ((image[0] << 6) | (image[1] << 4) |
                                (image[2] << 2) | image[3]))
        count = 0
        for words, mask in cubes:
            for w in words:
                if not mask & target[w]:
                    break
            else:
                count += 1
        table[key] = count
    assert table[((1, '1111'),) * 4] == 55296
    return table


class Gamma:
    """576 explicitly constructed permutations of the 24 elements of S4."""

    def __init__(self):
        index4 = {p: i for i, p in enumerate(P4)}
        V = (ID4, (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0))
        c, t = (1, 2, 0, 3), (1, 2, 3, 0)
        self.C = tuple(tuple(index4[compose(power(c, r), v)] for v in V)
                       for r in range(3))
        self.D = tuple(tuple(index4[compose(t, compose(power(c, r), v))] for v in V)
                       for r in range(3))
        c_axis = {y: (r, a) for r, level in enumerate(self.C)
                  for a, y in enumerate(level)}
        d_level = {y: r for r, level in enumerate(self.D) for y in level}
        self.elements = tuple(sorted({
            tuple(index4[compose(compose(a, y if eps == 1 else inverse(y)), inverse(b))]
                  for y in P4)
            for a in P4 for b in P4 if parity(a) == parity(b) for eps in (1, -1)
        }))
        assert len(self.elements) == 576
        self.index = {p: i for i, p in enumerate(self.elements)}
        self.identity = self.index[tuple(range(24))]
        self.inv = tuple(self.index[inverse(g)] for g in self.elements)
        self.sigma, self.delta, self.axes = [], [], []
        for g in self.elements:
            sigma = tuple(c_axis[g[level[0]]][0] for level in self.C)
            delta = tuple(d_level[g[level[0]]] for level in self.D)
            axes = tuple(tuple(c_axis[g[y]][1] for y in level) for level in self.C)
            assert sigma in P3 and delta in P3 and all(p in P4 for p in axes)
            for r in range(3):
                assert {c_axis[g[y]][0] for y in self.C[r]} == {sigma[r]}
                assert {d_level[g[y]] for y in self.D[r]} == {delta[r]}
            self.sigma.append(sigma)
            self.delta.append(delta)
            self.axes.append(axes)
        self.fibers = {s: tuple(i for i, sg in enumerate(self.sigma) if sg == s) for s in P3}
        assert all(len(fiber) == 96 for fiber in self.fibers.values())
        assert set(Counter(zip(self.sigma, self.delta)).values()) == {16}
        self.K = self.fibers[ID3]
        self.classes = {}
        for s in P3:
            remaining = set(self.fibers[s])
            classes = []
            while remaining:
                g = min(remaining)
                orbit = {self.mul(self.mul(k, g), self.inv[k]) for k in self.K}
                assert orbit <= remaining
                remaining -= orbit
                classes.append((g, len(orbit)))
            self.classes[s] = tuple(classes)

    @lru_cache(maxsize=None)
    def mul(self, a, b):
        return self.index[compose(self.elements[a], self.elements[b])]

    def pow(self, g, n):
        out = self.identity
        for _ in range(n):
            out = self.mul(g, out)
        return out

    def rows(self):
        return [dict(id=i, images=' '.join(map(str, g)),
                     sigma=''.join(map(str, self.sigma[i])),
                     delta=''.join(map(str, self.delta[i])),
                     axes=';'.join(''.join(map(str, p)) for p in self.axes[i]))
                for i, g in enumerate(self.elements)]


def fixed_edges(beta, local, gamma):
    index = {edge: i for i, edge in enumerate(EDGES)}
    image_edges, maps = [], []
    for u, v in EDGES:
        bu, bv = beta[u], beta[v]
        image_edges.append(index[tuple(sorted((bu, bv)))])
        left, right = gamma.delta[local[v]], inverse(gamma.delta[local[u]])
        maps.append(tuple(inverse(compose(compose(left, p), right)) if bu > bv
                          else compose(compose(left, p), right) for p in P3))
    result = 1
    for cycle in cycles(image_edges):
        fixed = 0
        for initial in P3:
            p = initial
            for edge in cycle:
                p = maps[edge][P3.index(p)]
            fixed += p == initial
        result *= fixed
    return result


def fixed_cubes(beta, local, sigma, gamma, table):
    factors, keys = [], []
    for level_cycle in cycles(sigma):
        start, length = level_cycle[0], len(level_cycle)
        labels, beta_power = [], []
        for u in range(4):
            v, r, p = u, start, ID4
            for _ in range(length):
                p = compose(gamma.axes[local[v]][r], p)
                v, r = beta[v], sigma[r]
            assert r == start
            labels.append(p)
            beta_power.append(v)
        key = wreath_key(beta_power, labels)
        factors.append(table[key])
        keys.append(key_text(key))
    return prod(factors), factors, keys


def frame_count(gamma, latin_table, progress):
    rows, numerator, total_weight = [], 0, 0
    sigma_types = [(ID3, 1), (representative((2, 1)), 3),
                   (representative((3,)), 2)]
    beta_types = [(REP4[t], sum(cycle_type(p) == t for p in P4)) for t in TYPES4]
    for sigma, sigma_weight in sigma_types:
        # Any choice in the fiber works; it need not split the quotient map.
        q = gamma.fibers[sigma][0]
        for beta, beta_weight in beta_types:
            block_cycles = cycles(beta)
            choices = [gamma.classes[power(sigma, len(c))] for c in block_cycles]
            count_before = len(rows)
            for chosen in product(*choices):
                local = [q] * 4
                weight = sigma_weight * beta_weight
                for cycle, (h, size) in zip(block_cycles, chosen):
                    local[cycle[-1]] = gamma.mul(h, gamma.inv[gamma.pow(q, len(cycle) - 1)])
                    weight *= size * 96 ** (len(cycle) - 1)
                assert all(gamma.sigma[g] == sigma for g in local)
                edge_fixed = fixed_edges(beta, local, gamma)
                cube_fixed, factors, keys = fixed_cubes(beta, local, sigma, gamma, latin_table)
                fixed = edge_fixed * cube_fixed
                contribution = weight * fixed
                numerator += contribution
                total_weight += weight
                rows.append(dict(sigma=''.join(map(str, sigma)), beta=''.join(map(str, beta)),
                                 products=' '.join(str(h) for h, _ in chosen),
                                 locals=' '.join(map(str, local)), weight=weight,
                                 fixed_edges=edge_fixed,
                                 latin_keys=' / '.join(keys),
                                 latin_factors=' '.join(map(str, factors)),
                                 fixed_parameters=fixed, contribution=contribution))
            progress(f'Frame action: sigma={sigma}, beta={beta}: {len(rows)-count_before} rows')
    order = 24 * 6 * 96 ** 4
    assert total_weight == order and numerator % order == 0
    return rows, dict(order=order, burnside_numerator=numerator, orbits=numerator // order,
                      rows=len(rows), weight_sum=total_weight)


def rank_binary(vectors):
    pivots = {}
    for x in vectors:
        while x:
            bit = x.bit_length() - 1
            if bit in pivots:
                x ^= pivots[bit]
            else:
                pivots[bit] = x
                break
    return len(pivots)


def affine_counts(progress):
    """Burnside on F_2^30/S, for AGL(4,2) and the block stabilizer.

    Hyperplanes are (a,b), with 1<=a<=15, b in F2, indexed 2*(a-1)+b.
    M denotes the action on normal covectors; the action is
      (a,b) -> (M*a, b + (M*a).t).
    As M varies over GL(4,2), this enumerates all affine point actions.
    """
    # The five sign-change columns belonging to points 0,1,2,4,8 span S.
    basis_points = (0, 1, 2, 4, 8)
    syndrome = [sum(1 << j for j, p in enumerate(basis_points)
                    if ((a & p).bit_count() & 1) == b)
                for a in range(1, 16) for b in range(2)]
    assert rank_binary(syndrome) == 5
    parity_dot = [[(a & t).bit_count() & 1 for a in range(16)] for t in range(16)]
    hist_a, hist_w = Counter(), Counter()
    matrices = 0
    for a in range(1, 16):
        for b in range(1, 16):
            span2 = {0, a, b, a ^ b}
            if len(span2) != 4:
                continue
            for c in range(1, 16):
                if c in span2:
                    continue
                span3 = span2 | {v ^ c for v in span2}
                for d in range(1, 16):
                    if d in span3:
                        continue
                    matrices += 1
                    columns = (a, b, c, d)
                    image = [0] * 16
                    for v in range(1, 16):
                        bit = v & -v
                        image[v] = image[v ^ bit] ^ columns[bit.bit_length() - 1]
                    # W = span(e0,e1). M must preserve its annihilator.
                    in_w = (c & 3) == 0 and (d & 3) == 0
                    for t in range(16):
                        permutation = [2 * (image[v] - 1) + (bit ^ parity_dot[t][image[v]])
                                       for v in range(1, 16) for bit in range(2)]
                        unseen, number_cycles, projected = (1 << 30) - 1, 0, []
                        while unseen:
                            start = (unseen & -unseen).bit_length() - 1
                            v, summed = start, 0
                            while unseen & (1 << v):
                                unseen ^= 1 << v
                                summed ^= syndrome[v]
                                v = permutation[v]
                            assert v == start
                            number_cycles += 1
                            projected.append(summed)
                        rank = rank_binary(projected)
                        hist_a[number_cycles, rank] += 1
                        if in_w:
                            hist_w[number_cycles, rank] += 1
        if a % 3 == 0:
            progress(f'Affine actions: {matrices} of 20160 linear maps processed')
    assert matrices == 20160

    def finish(histogram, order):
        assert sum(histogram.values()) == order
        rows = [dict(cycles=c, projected_rank=r, fixed_dimension=c-r,
                     fixed_cosets=2 ** (c-r), multiplicity=n,
                     contribution=n * 2 ** (c-r))
                for (c, r), n in sorted(histogram.items())]
        numerator = sum(row['contribution'] for row in rows)
        assert numerator % order == 0
        return rows, dict(order=order, burnside_numerator=numerator, orbits=numerator // order,
                          weight_sum=sum(histogram.values()), rows=len(rows))

    rows_a, result_a = finish(hist_a, 322560)
    rows_w, result_w = finish(hist_w, 9216)
    return rows_a, result_a, rows_w, result_w


def csv_bytes(rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode('ascii')


def json_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True) + '\n').encode('ascii')


def compute(progress=print):
    start = time.monotonic()
    cube_values, cubes = latin_cubes()
    progress(f'Latin cubes: {len(cubes)} from 576 Latin squares')
    latin_table = latin_fixed_table(cubes)
    progress(f'Latin fixed-point table: {len(latin_table)} wreath-product types')
    gamma = Gamma()
    progress('Gamma: 576 permutations; ker(sigma): 96 elements')
    frame_rows, frame = frame_count(gamma, latin_table, progress)
    progress(f'N_G = {frame["orbits"]}')
    rows_a, affine, rows_w, stabilizer = affine_counts(progress)
    number = frame['orbits'] - stabilizer['orbits'] + affine['orbits']
    summary = dict(format_version=1, latin_cubes=len(cubes), gamma_order=576,
                   parameter_count=6 ** 6 * len(cubes) ** 3,
                   frame=frame, affine=affine, block_stabilizer=stabilizer,
                   isometry_classes=number,
                   formula='N = N_G - N_W + N_A')
    latin_text = ''.join(''.join(map(str, c)) + '\n' for c in cube_values).encode('ascii')
    class_rows = [dict(sigma=''.join(map(str, s)), representative=g, size=size)
                  for s in P3 for g, size in gamma.classes[s]]
    files = {
        'latin_cubes.txt.gz': gzip.compress(latin_text, mtime=0),
        'latin_fixed.csv': csv_bytes([dict(type=key_text(key), fixed_cubes=value)
                                     for key, value in latin_table.items()]),
        'gamma.csv': csv_bytes(gamma.rows()),
        'kernel_conjugacy.csv': csv_bytes(class_rows),
        'frame_burnside.csv': csv_bytes(frame_rows),
        'affine_burnside.csv': csv_bytes(rows_a),
        'block_stabilizer_burnside.csv': csv_bytes(rows_w),
        'summary.json': json_bytes(summary),
    }
    progress(f'N_W = {stabilizer["orbits"]}; N_A = {affine["orbits"]}')
    progress(f'N = {number}; elapsed {time.monotonic()-start:.1f} seconds')
    return files, summary


def sha256(data):
    return hashlib.sha256(data).hexdigest()
