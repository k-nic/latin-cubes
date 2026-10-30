# Mathematical method

This document explains every compression used by the verifier. All
permutations are stored as tuples of images; `compose(p,q)` means p after q.

## 1. The finite objects

Identify K with `{0,1,2,3}`. A Latin cube is represented by a map
F:K^3 -> K which is bijective in each argument. Its associated 64-word subset
of K^4 is `{(a,b,c,F(a,b,c))}`.

The generator first enumerates every 4 by 4 Latin square using row and column
constraints. It obtains 576 squares. Two squares are adjacent when their
entries differ at every position. The four slices of a Latin cube form an
ordered clique of size four in this graph, and every such ordered clique is a
Latin cube. There are 2,304 unordered cliques, giving 2,304 times 24 = 55,296
ordered cubes. The generator explicitly constructs the cubes and checks that
there are no duplicates. This enumeration does not import a classification
or assume that a supplied list is complete.

The parameter space is P = S3^6 x L^3, of cardinality
7,888,395,046,188,220,416. Its six permutation factors are indexed by the edges
of the complete graph on four blocks.

## 2. The local group and the frame action

Construct S4 explicitly, and let

$$
V=\{1,(01)(23),(02)(13),(03)(12)\},\quad
c=(012),\quad t=(0123).
$$

The three C-levels are the ordered cosets c^r V, and the three D-levels are
t c^r V. Axes in a C-level are labeled by the indicated order of V. Changing
these labels changes the coordinate description but not the counts.

The local group Gamma consists of the 576 distinct permutations

$$
y\longmapsto a y^e b^{-1},\qquad
a,b\in S_4,\quad \operatorname{sgn}(a)=\operatorname{sgn}(b),\quad e=\pm1.
$$

The program constructs these permutations on all 24 elements of S4, without
using floating-point quaternion coordinates. It reads off the C-level
permutation sigma, the D-level permutation delta, and the three four-symbol
axis maps. Each sigma-fiber has size 96. Every pair (sigma,delta) occurs 16
times, as required by the draft.

The effective frame group is

$$
\overline G=\{(\beta;g_0,g_1,g_2,g_3):
\beta\in S_4,\quad g_u\in\Gamma_\sigma
\text{ for a common }\sigma\in S_3\},
\quad |\overline G|=24\cdot6\cdot96^4.
$$

For an oriented edge u<v with label p in S3, its image has label
delta_v p delta_u^{-1}; invert this label if beta reverses the order of its
endpoints. For a Latin cube at level r, send the symbol in coordinate u
through the r-th axis map of g_u, put it in coordinate beta(u), and move the
cube to level sigma(r). These are exactly the parameter actions specified in
the draft.

## 3. Compressing the frame-group Burnside sum

Set K0 = ker(sigma:Gamma -> S3), of order 96. (K0 is a group of local
symmetries; it is not the four-symbol alphabet K.) The program explicitly
computes all K0-conjugacy orbits in every fiber Gamma_s. The identity fiber
has ten such orbits, a transposition fiber six, and a 3-cycle fiber four.

Fix a common level permutation sigma and a block permutation beta. On a
cycle `(u0,...,u(l-1))` of beta, the product

$$
h=g_{u_{l-1}}\cdots g_{u_0}
$$

belongs to Gamma_(sigma^l). Each possible h arises from exactly 96^(l-1)
tuples of local maps. Conjugation by K0 independently in the four blocks
conjugates h by K0 at the starting block. Consequently the fixed-parameter
count is constant when this product varies within one K0-conjugacy orbit.

For clarity, choose any q in Gamma_sigma. A representative with product h
is obtained by putting q on the first l-1 positions and h q^(-(l-1)) on the
last. Every original tuple with product in the conjugacy orbit of h is
conjugate to this representative by an element of K0^4. To see this, choose
the change of basis at u0 to conjugate its product to h, then choose the
successive changes of basis recursively to turn the first l-1 maps into q.
Each change of basis lies in K0 because the old and new local maps have the
same sigma. No splitting of Gamma -> S3 is assumed.

Only the three conjugacy types of sigma and the five conjugacy types of beta
need be used. Conjugating by a common local element transports conjugate
sigma-fibers, and relabeling the blocks transports conjugate beta. Thus a
row with chosen product orbits C_j on the block cycles has multiplicity

$$
m=|\operatorname{Cl}_{S_3}(\sigma)|
  |\operatorname{Cl}_{S_4}(\beta)|
  \prod_j |C_j|\,96^{\ell_j-1}.
$$

This gives 13,392 **weighted representative rows**, not necessarily distinct
conjugacy classes of the whole frame group. The multiplicities sum to
12,230,590,464, its full order.

### Fixed edge parameters

Follow each cycle of beta on the six unordered edges. Try each of the six
possible labels on its first edge, propagate it using the defining action,
and retain it if the label agrees after returning. Multiply these counts
over edge cycles. This is exactly the number of fixed elements of S3^6.

### Fixed Latin-cube parameters

Follow each cycle of sigma on the three levels. If its length is k, the
initial Latin cube must be fixed by the return action of the frame element
raised to the k-th power; all other cubes on the level cycle are then
determined. Multiply the return-map fixed counts over level cycles.

A return action belongs to H = S4 wr S4, acting by four independent symbol
permutations and a permutation of the four coordinates. This group preserves
the set of Latin cubes. Its conjugacy types are specified by the coordinate
cycle lengths and the conjugacy type in S4 of the product of the symbol
maps around each cycle. There are 190 such colored partitions of four.

For each of the 190 types the program constructs a representative, applies
it to every one of the 55,296 cubes, and counts those it preserves. These
are the entries of `latin_fixed.csv`. Thus lookup of a return action uses a
proved conjugacy invariant, not a heuristic reduction.

The product of the edge and Latin-cube factors is the number F of fixed
parameters. The contribution of a weighted row is mF. Burnside's lemma gives

$$
N_G=\frac{49\,811\,962\,573\,810\,040\,832}
              {12\,230\,590\,464}
    =4\,072\,735\,713.
$$

## 4. The exceptional correction

Write a point of F2^4 as an integer from 0 to 15. The 30 affine hyperplanes
are `(a,b)`, with a in `{1,...,15}`, b in `{0,1}`, representing a dot x = b.
Let U = F2^30. The sign-change subspace S is spanned by the incidence
columns of the 16 points. The columns for points 0,1,2,4,8 form a basis,
so dim S = 5 and dim U/S = 25.

The verifier enumerates all 20,160 invertible binary 4 by 4 matrices and all
16 translations, giving all 322,560 affine maps. It restricts to the 9,216
maps preserving the partition into cosets of
W = span(e0,e1) for the second count. In particular, these maps may translate
W to a different coset; the relevant stabilizer preserves the block
partition, or equivalently the direction W, rather than fixing W pointwise
or setwise as an affine subset. This is the stabilizer with the form
`(u,v) -> (Bu+d, Av+Cu+e)` in the draft.

The main program enumerates the action on normal covectors as

$$
(a,b)\longmapsto (Ma,b+(Ma)\mathbin{\cdot}t).
$$

As M runs through GL(4,2), these are all affine actions (the corresponding
linear action on points is M^(-T)). Preservation of the block direction is
equivalent to preservation by M of the annihilator of W.

Let P_h be the permutation of the 30 hyperplanes induced by h. Since S is
invariant, the fixed-space dimension on the quotient is

$$
d_h=30-\dim\bigl(\operatorname{im}(P_h-I)+S\bigr).
$$

If P_h has c cycles, its image has dimension 30-c. Projection onto the
quotient by this image is given by taking the parity sum on each cycle.
If the five basis columns of S have rank r after this projection, then

$$
d_h=c-r,\qquad |\operatorname{Fix}_{U/S}(h)|=2^{c-r}.
$$

The verifier computes this binary rank and records the multiplicities of
each pair (c,r), separately for both groups. The resulting sums are

$$
N_A=\frac{192\,890\,880}{322\,560}=598,\qquad
N_W=\frac{70\,871\,040}{9\,216}=7\,690.
$$

The optional audit independently enumerates the linear maps on points,
treats hyperplanes as 16-bit point subsets, and evaluates the dimension by
Gaussian elimination on the 30 columns of P_h-I together with the five
columns of S. It does not use the cycle-projection rank formula.

## 5. From counts to arrangements

The preceding computations certify N_G, N_W, and N_A. The draft proves that
parameters in the generic stratum are isometric precisely when they are in
the same frame-group orbit, and that the exceptional stratum is classified
by the affine action above. The former contributes N_G-N_W and the latter
contributes N_A. Combining these geometric results with the certified finite
counts gives 4,072,728,621 isometry classes.

Verification does not list all isometry representatives, evaluate an
approximate Gram-matrix invariant, or assume that frame equivalence always
equals isometry. The exceptional correction is essential: the uncorrected
frame count exceeds the isometry count by 7,092.
