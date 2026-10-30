# Certificate data format

Text files use ASCII, Unix newlines, and decimal integers. CSV files have a
header row. Indices start at zero. Permutations are tuples of images, not
cycle notation. The strings `0123` and `012` denote identities.

## `latin_cubes.txt.gz`

Decompress with Python's `gzip` module or an ordinary gzip utility. Each of
the 55,296 lines contains 64 digits in `{0,1,2,3}`, specifying

```text
F(0,0,0), F(0,0,1), ..., F(3,3,3).
```

The input index is `16*a + 4*b + c`. Lines are lexicographically ordered.
They represent the word sets `{(a,b,c,F(a,b,c))}`. The internal word integer
is `64*a + 16*b + 4*c + d`; it is used only for fast exact bitset operations.
Gzip metadata has a zero timestamp. Different Python/zlib versions can
produce different valid compressed bytes, so regeneration compares the
decompressed text; the stored-byte hash still checks the delivered archive.

## `latin_fixed.csv`

`type` is a semicolon-separated list of `length:product_type` pairs. Here
`length` is a coordinate-cycle length and `product_type` is the partition of
4 describing the symbol permutation around that cycle. The five possible
types are `1111`, `211`, `22`, `31`, `4`. For example,
`1:1111;1:1111;1:1111;1:1111` is the identity and fixes 55,296 cubes.
`fixed_cubes` is the number of preserved cubes.

## `gamma.csv`

- `id`: index of a Gamma element in lexicographic order of its permutation
  on the 24 lexicographically ordered elements of S4.
- `images`: the 24 images, separated by spaces.
- `sigma`, `delta`: induced C-level and D-level permutations.
- `axes`: the four-symbol map on each of the three C-levels, separated by
  semicolons. The target level is `sigma[r]`.

The C-levels are c^r V, with c=(012), and the D-levels are t c^r V, with
t=(0123); V is ordered as in `METHOD.md`.

## `kernel_conjugacy.csv`

Each row is an orbit under conjugation by ker(sigma): `sigma` specifies the
fiber, `representative` is its least Gamma index, and `size` is its orbit
size. The sizes in each fiber sum to 96.

## `frame_burnside.csv`

- `sigma`, `beta`: common level permutation and block permutation.
- `products`: Gamma indices of the chosen block-cycle products.
- `locals`: Gamma indices of the four local maps of the representative.
- `weight`: number of group elements represented by this row, including
  the S3 and S4 conjugacy-type multiplicities.
- `fixed_edges`: fixed points on S3^6.
- `latin_keys`: return-map types for the level cycles, separated by ` / `.
- `latin_factors`: corresponding fixed-cube counts, separated by spaces.
- `fixed_parameters`: `fixed_edges` times the product of `latin_factors`.
- `contribution`: `weight * fixed_parameters`.

Cycles are traversed in the direction of the permutation, starting at
their least element; cycles are ordered by their least element. Thus the
lists of products and factors are unambiguous. There are 13,392 rows.

Summing `weight` gives 12,230,590,464. Summing `contribution` and dividing by
that number gives N_G. These rows need not be distinct conjugacy classes
of the full frame group; their weights are justified in `METHOD.md`.

## `affine_burnside.csv` and `block_stabilizer_burnside.csv`

- `cycles`: number c of cycles of the permutation on 30 hyperplanes.
- `projected_rank`: rank r of the sign-change subspace after cycle-sum
  projection, over F2.
- `fixed_dimension`: c-r.
- `fixed_cosets`: 2^(c-r), the number of fixed elements in F2^30/S.
- `multiplicity`: number of group elements with this pair (c,r).
- `contribution`: `multiplicity * fixed_cosets`.

Divide the sum of the last column by the sum of `multiplicity` to obtain
N_A or N_W, respectively. Aggregating by (c,r) is just a histogram of an
explicit enumeration of every group element; no affine conjugacy-class
classification is assumed.

## Summary and integrity

`summary.json` records exact orders, numerators, row counts, parameter-space
size, and the final correction. JSON numbers here are exact integers.
Software using IEEE-754 doubles for JSON integers should instead read them
as arbitrary-precision integers: some values exceed 2^53.

`manifest.json` maps each data filename to its SHA-256 digest. Integrity
hashes alone do not establish the mathematical count: `verify.py` also
reconstructs and compares all data. `SHA256SUMS` at the folder root covers
the delivered code, notes, section, and validation records as well.
