# Vanishing ideals in Arf affine spaces

**GPT 6.3, Opus 5.5 and Lynx 2.2** (December 2026)

## Summary

We study the affine spaces obtained by dropping the 2 normalization equations of the
noncommutative Arf spheres. The main results are as follows:

- Finite matrices arbitrarily close to the origin recover every affine crossing ideal,
  with testing sizes polynomial in the degree.
- In the exceptional case, where only the order on each edge is kept, the irreducible
  points are classified and the exact testing size is computed. It grows like 2^(d/4).
- In the 2 extreme cases the testing size is computed exactly when there are enough
  coordinates.
- The vanishing ideals of projective cones are described, and local matrix tests are
  transferred to whole families of affine manifolds by a unitary coordinate.
- The sphere algebra embeds into a skew Laurent algebra over a graph product, over every
  field. This settles matrix separation for the spheres and gives polynomial size tests.
- Near a scalar point and near its permutation multiples, the local tests recover
  different ideals, which are determined.

## Contents

- `102.pdf`, `102.tex`: the paper.
- Python programs, listed below.

## Programs

| File | Content | Section |
|------|---------|---------|
| `traces.py` | finite matrix tests in 2 coordinates through degree 6 for 12 forbidden sets, colored walks for binary lists | 1, 2 |
| `walks.py` | the 2 colored walks for all Arf sets of small conductor | 1 |
| `ideals.py` | ideal counts of syllable posets, and the gain from the first to the second multiplicity | 2, 3 |
| `extremes.py` | exact testing sizes in the case where all crossings are allowed, for 2 and 3 coordinates | 2, 12 |
| `chains.py` | tensor chains, the exact sizes of the exceptional space and their witnesses | 4, 5 |
| `sizes.py` | the minimax formula for the exceptional space through degree 24 | 5 |
| `sphere.py` | the sphere embedding in low degree, over a finite field | 10 |

## Running the code

Each program runs on its own with Python 3.9 or later:

```sh
python3 traces.py
```

`chains.py` also uses numpy, the other programs use the standard library only. None of
them reads input or writes files. `sphere.py` takes the degree and the generation degree
as arguments, for instance `python3 sphere.py 6 8`, and the number of coordinates from
the variable NCOORD, which is 2 by default. Each program takes at most a couple of
minutes.
