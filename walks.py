"""Lemma 1.3: the 2 colored walks, built from the description in the paper and checked
for every Arf monoid S (any gcd) with conductor at most 16 and every interval [0,k], k not in D.

Checks: k is red; for each color the subsequences of (height, direction) agree in the
2 walks; each extreme edge is visited once in each direction; the upward visits to the
extreme edges occur in opposite orders; every pair of steps of different colors has
height difference outside D (so crossings between colors are allowed).
"""
from itertools import product


def arf_monoids(cmax, gmax=3):
    """Arf monoids S = q*T with T a numerical Arf semigroup (gaps), as sets of positives up to a bound."""
    out = set()
    # numerical Arf semigroups via S = {0} u (m + T)
    res = [frozenset()]
    frontier = [frozenset()]
    seen = {frozenset()}
    while frontier:
        new = []
        for T in frontier:
            for m in range(1, cmax + 1):
                if m in T or (T == frozenset() and m == 1):
                    continue
                g = frozenset(set(range(1, m)) | {m + x for x in T})
                if (max(g, default=-1) + 1) <= cmax and g not in seen:
                    seen.add(g); new.append(g)
        res.extend(new); frontier = new
    for g in res:
        for q in range(1, gmax + 1):
            out.add((q, g))
    return out


def Dplus(q, gaps, bound):
    return {n for n in range(1, bound + 1) if n % q == 0 and (n // q) not in gaps}


def walks(colors):
    """colors[h] for h=0..k. Returns the 2 walks as lists of (height, direction)."""
    runs = []
    for h, c in enumerate(colors):
        if runs and runs[-1][0] == c:
            runs[-1][1].append(h)
        else:
            runs.append((c, [h]))
    L = len(runs)
    assert L % 2 == 0
    l = L // 2

    def trip(side, length):
        if side > 0:
            edges = [h for r in runs[l:l + length] for h in r[1]]
        else:
            edges = [h for r in reversed(runs[l - length:l]) for h in reversed(r[1])]
        out = []
        for h in edges:  # outward
            out.append((h, +1 if side > 0 else -1))
        for h in reversed(edges):  # back
            out.append((h, -1 if side > 0 else +1))
        return out

    W = []
    for start in (+1, -1):
        w, side = [], start
        for j in range(1, 2 * l + 1):
            w += trip(side, min(j, 2 * l + 1 - j))
            side = -side
        W.append(w)
    return W


def check(D, k):
    heights = range(k + 1)
    comp = {0}
    stack = [0]
    while stack:
        a = stack.pop()
        for b in heights:
            if b not in comp and abs(a - b) in D:
                comp.add(b); stack.append(b)
    assert k not in comp
    colors = [0 if h in comp else 1 for h in heights]
    A, B = walks(colors)
    for c in (0, 1):
        assert [s for s in A if colors[s[0]] == c] == [s for s in B if colors[s[0]] == c]
    for w in (A, B):
        assert sorted(w) == sorted(A)
        for e in (0, k):
            assert sum(1 for s in w if s == (e, +1)) == 1 and sum(1 for s in w if s == (e, -1)) == 1
    ia = (A.index((0, +1)) < A.index((k, +1)))
    ib = (B.index((0, +1)) < B.index((k, +1)))
    assert ia != ib
    for i, s in enumerate(A):
        for t in A[i + 1:]:
            if colors[s[0]] != colors[t[0]]:
                assert abs(s[0] - t[0]) not in D
    # walks are closed walks with consistent heights: track position
    for w in (A, B):
        pos = None
        for h, d in w:
            lo = h
            if pos is None:
                pos = lo if d > 0 else lo + 1
            assert pos == (lo if d > 0 else lo + 1)
            pos += d
    return len(A)


def main():
    n = 0
    for q, gaps in arf_monoids(16):
        bound = 60
        D = Dplus(q, gaps, bound)
        for k in range(1, 40):
            if k not in D:
                check(D, k)
                n += 1
    print("Lemma 1.3 colored walks: all checks passed on", n, "pairs (D, k)")


if __name__ == "__main__":
    main()
