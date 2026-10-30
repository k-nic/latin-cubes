# Counting certificate for 4320-point kissing arrangements in R16

This folder certifies the finite counts in the reduction

$$
N=N_G-N_W+N_A
 =4\,072\,735\,713-7\,690+598
 =4\,072\,728\,621.
$$

The notation and reduction are those of Corollary 2.18 of the supplied draft,
*Latin cubes of order 4 and 4320-point quaternionic constructions in R16*.
The certificate is a collection of exact fixed-point tables, together with a
small program that regenerates them from the definitions. It does not need a
list of billions of arrangements or a computer algebra system.

## Verify

Use **Python 3.10 or newer**, with no third-party packages and no network access:

```sh
cd counting-certificate
python3 verify.py
```

On Windows, `py -3 verify.py` is an alternative when the Python launcher is
installed. Do not use Python's `-O` option.

The final line reporting the count is:

```text
PASS: N_G - N_W + N_A = 4,072,728,621
```

This command reconstructs **all** 55,296 Latin cubes; all 576 elements of
the local group; their relevant conjugacy orbits; the 190 Latin-cube
fixed-point counts; all 13,392 weighted rows in the frame-group Burnside sum;
and the affine and block-stabilizer counts. It then compares the reconstructed
data with the supplied files. Merely passing the checksums is not sufficient.
The full computation took approximately seven seconds on the preparation
machine; running time depends on the computer and Python version.

An additional audit uses different counting procedures:

```sh
python3 audit.py
```

It enumerates the affine actions as maps on the 16 **points**, induces their
hyperplane permutations, and performs direct Gaussian elimination in
F2^30. It checks every one of the 322,560 maps. It also checks 37 frame actions
by enumerating all 46,656 edge assignments and the Latin cubes directly,
without using the wreath-product fixed-point lookup. This audit supplements
the complete regeneration in `verify.py`; the 37 samples alone are not a
verification of the full frame count.

To rebuild the stored data deliberately, run `python3 generate.py`. This
overwrites `data/`; verification itself never changes the data.

## Results

| Action | Group order | Burnside numerator | Orbits |
|---|---:|---:|---:|
| Frame action on the full parameter space | 12,230,590,464 | 49,811,962,573,810,040,832 | 4,072,735,713 |
| Block stabilizer on F2^30/S | 9,216 | 70,871,040 | 7,690 |
| AGL(4,2) on F2^30/S | 322,560 | 192,890,880 | 598 |

Thus the generic stratum contributes 4,072,728,023 classes and the exceptional
stratum contributes 598 classes. All calculations use arbitrary-size integers
and exact arithmetic over F2; there are no numerical tolerances.

## Contents

| File | Purpose |
|---|---|
| `counting.py` | Finite constructions and exact counting algorithms |
| `verify.py` | Regenerate every data file and compare its contents |
| `audit.py` | Additional Gaussian-elimination and literal-enumeration checks |
| `generate.py` | Rebuild the certificate data |
| `METHOD.md` | Mathematical justification of the compression and fixed-point formulas |
| `DATA_FORMAT.md` | Encodings and column descriptions |
| `data/latin_cubes.txt.gz` | All 55,296 Latin cubes, in a documented text format |
| `data/latin_fixed.csv` | 190 fixed-point counts for S4 wr S4 |
| `data/gamma.csv` | All 576 local permutations and their induced level/axis maps |
| `data/kernel_conjugacy.csv` | Conjugacy orbits under ker(sigma) in each fiber |
| `data/frame_burnside.csv` | 13,392 weighted representative rows for the frame action |
| `data/affine_burnside.csv` | Fixed-space histogram for AGL(4,2) |
| `data/block_stabilizer_burnside.csv` | Fixed-space histogram for the block stabilizer |
| `data/summary.json` | Group orders, exact sums, and the resulting counts |
| `data/manifest.json` | SHA-256 hashes of the data files |
| `paper/final-section.tex` | Final section ready to insert before the bibliography |
| `paper/link-config.example.tex` | Template for the GitHub link in the paper |
| `paper/notation-correction.tex` | Clarifies that the block group stabilizes the coset partition |
| `validation/` | Results of the verification and audit performed before delivery |
| `SHA256SUMS` | Integrity hashes for the delivered folder |

## Add the section and publish the folder

1. Upload this `counting-certificate` folder to the chosen GitHub repository.
2. Obtain the resulting commit hash. Use a URL containing that hash so the paper
   refers to a fixed version, for example the form shown in
   `paper/link-config.example.tex`.
3. Define `\CountingCertificateURL` in the paper's preamble using the actual
   URL. The example contains explicit `OWNER`, `REPOSITORY`, and `COMMIT`
   placeholders; it is not an existing public address.
4. Insert the contents of `paper/final-section.tex` after the isometry-count
   reduction and before the references. The section uses only standard LaTeX
   mathematics and `hyperref`.

The section label is `sec:counting-certificate`; the earlier forward reference
after the statement that there are 55,296 Latin cubes can point to this label.

The supplied latest draft is a PDF; this folder therefore supplies the new
section as LaTeX for insertion into its source, without reconstructing or
replacing the rest of that draft.

### A notation clarification for the draft

The proof of Theorem 2.17 uses all affine maps preserving the **partition into
cosets of W**, including all translations. This group has order 9,216. The
notation `Stab_AGL(4,2)(W)` can instead be read as the setwise stabilizer of
the single affine subset W, which has order 2,304. The certificate uses the
former, as required by the proof and by the reported final count.
`paper/notation-correction.tex` defines it unambiguously as H_W and supplies
the corresponding expression for N_W.

## What is certified

The computation verifies the three finite orbit counts in the paper. Their
interpretation as **full Euclidean isometry classes** uses the geometric
results proved in the paper: generic rigidity, classification of the
exceptional stratum, and the correction formula. These mathematical results
are the interface between the certificate and the kissing arrangements; the
program is not a formal proof assistant for those theorems. The certificate
does not assert that 4320 is the optimal kissing number in dimension 16.
