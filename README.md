# Vanishing ideals in Arf affine spaces

Run the scripts in this folder with Python 3.9 or later. Use the normal
interpreter with assertions enabled. Only `chains.py` needs numpy; the others
use the standard library.

```sh
python3 traces.py
python3 sizes.py
python3 walks.py
python3 chains.py
python3 ideals.py
python3 extremes.py
python3 sphere.py 6 8
NCOORD=3 python3 sphere.py 4 6
```

No external data are used. The scripts print their results and write no
files. `extremes.py` takes about 1.5 minutes, `sphere.py 6 8` about 1 minute,
the others a few seconds.

## Finite matrix tests

For each of 12 choices of forbidden distances, `traces.py` enumerates all
5,460 nonempty words in two coordinates and their adjoints through degree 6.
The positive forbidden sets are empty, the tails starting at 1, 2 and 3,
the positive even integers, and the union of 2 with the tail starting at 4.
Each is tested with both choices at zero.

Within each multiset of signed, labeled steps at fixed heights, the script
compares direct legal matchings with the extreme matrix entry on the
order ideals of a reduced syllable order. It uses a target with at least
as many syllables as the word being tested. Only transitions adding an
occurrence can contribute to the selected monomial. It also checks
eligibility for the two orientations of independent edges, disjoint
supports at equal commuting heights and the elementary size bounds.

The second calculation checks all 2,047 binary lists of length 2 through
12 with the left color fixed to 0 and the right color fixed to 1. It
compresses constant runs, forms both walks and expands the runs again.
It marks every visit of the endpoint color in each longest trip. It
checks equality of the two projections for each color, reversal of the
extreme visits and preservation of dummy pairs indexed by trip and height.

## Exceptional affine space

For at least two coordinates and forbidden set {0}, `sizes.py` evaluates
the minimax formula of the paper through degree 24. It visits all 30,198
admissible marked segments with a 3 or 4 and tests 552,869 orientations,
including reflections separately. At each fixed number of left-heavy
middle edges it verifies the minimum by placing those first among the
edges numbered 3. The last step takes running maxima including the
lower bound from degree alone. The program compares each result with
the closed formula in the paper.

| Degree | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Minimum size | 1 | 2 | 3 | 4 | 6 | 7 | 9 | 11 | 13 | 16 | 20 | 24 |
| Degree | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 |
| Minimum size | 30 | 34 | 42 | 50 | 62 | 72 | 88 | 104 | 132 | 148 | 180 | 212 |

These finite checks illustrate the constructions. The arguments in the
paper establish the statements for arbitrary degree.

## Colored walks for all Arf sets (Lemma 1.3)

`walks.py` builds the 2 colored walks exactly as in the proof, for every Arf
monoid S = qT with T numerical Arf of conductor at most 16 and q = 1, 2, 3, and
every interval [0, k] with k not in D and k < 40: 11307 cases. It checks all the
assertions of the lemma, and that steps of different colors are at distances
outside D.

## Tensor chains (Sections 4 and 5)

`chains.py` recomputes the minimax formula of Theorem 5.1 from the dimensions of
Theorem 4.2, and compares it with Corollary 5.2 through degree 22. It checks that
random tensor chains satisfy all relations of J_{0} through degree 6. For
d = 3, ..., 9 it checks that the witness of Theorem 5.1 for an optimal segment
survives on a generic chain of size K(d), and vanishes on generic chains of all
shapes of smaller total size and on scalar cycles.

## Ideal counts (Theorems 2.2 and 3.1)

`ideals.py` counts the order ideals of the syllable posets of sampled walks,
checks the bounds (1 + n/m)^m for 0 in D and 4^m (n + 1) for D = {m, m+1, ...},
and reports the largest counts for D = {4, 6, 8, 9, ...}, where m = 4 and m' = 2.

## The extreme case D empty (Theorem 2.4)

`extremes.py` computes K(d) exactly for D empty, for N = 2 through degree 9 and
N = 3 through degree 7. Zero kernels are proved by full rank modulo a prime, and
nonzero kernels by explicit integer vectors checked exactly. The results are
1, 2, 3, 3, 4, 5, 6, 7, 8 for N = 2, and K(d) = d for N = 3.

## The sphere embedding (Theorem 10.4)

`sphere.py d dT` works over F_p, p = 1000003. It compares the rank of the images
of the words of degree at most d in the graph product model, computed with the
normal form of Lemma 6.1 and the site bases of Section 11, with the dimension of
P_D in degree at most d modulo the sphere ideal generated in degree at most dT.
Equality proves injectivity in degree at most d. The number of coordinates is
set by NCOORD (default 2). With N = 2 the 2 numbers agree for 10 sets D through
degree 7, and with N = 3 for 6 sets through degree 4 and 3 sets through degree 5.
