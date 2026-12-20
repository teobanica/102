"""Theorem 2.4: exact testing sizes K(d) for the affine space with D empty.

For D empty a trace is the multiset of its steps (height, direction, label).
By the proof of Theorem 2.4 the irreducible points are scalar weighted shifts on
paths and cycles, a path detects exactly the combinations containing a trace
whose heights fit in it, and a cycle of length n sees a trace through the
multiset of its steps with heights taken modulo n.  For fixed numbers u, v of
upward and downward steps, the least size s(u,v) is the least s such that no
nonzero combination of traces spanning at least s edges vanishes on all cycles
of length at most s.  Then K(d) = max s(u,v) over u + v <= d.

Zero kernels are proved by full rank modulo the prime p (which implies full
rank over Q).  Nonzero kernels are proved by an explicit integer vector, found
by exact elimination over Q and checked exactly.
"""
import sys
from fractions import Fraction
from itertools import permutations, product
from math import gcd

P = 1000003


def traces(u, v, N):
    out = set()
    for steps in set(permutations([1] * u + [-1] * v)):
        for labs in product(range(N), repeat=u + v):
            h, ms = 0, []
            for s, a in zip(steps, labs):
                if s > 0:
                    ms.append((h, 1, a)); h += 1
                else:
                    h -= 1; ms.append((h, -1, a))
            out.add(tuple(sorted(ms)))
    return sorted(out)


def span(t):
    hs = [x[0] for x in t]
    return max(hs) - min(hs) + 1


def system(T, s):
    cols = [t for t in T if span(t) >= s]
    rows = {}
    for n in range(1, s + 1):
        for j, t in enumerate(cols):
            key = (n, tuple(sorted((h % n, e, a) for h, e, a in t)))
            rows.setdefault(key, set()).add(j)
    return cols, list(rows.values())


def rank_mod_p(rows, m):
    piv = {}
    for r in rows:
        r = {j: 1 for j in r}
        while r:
            c = min(r)
            if c in piv:
                f = r[c]
                for k, v in piv[c].items():
                    r[k] = (r.get(k, 0) - f * v) % P
                    if r[k] == 0:
                        del r[k]
            else:
                inv = pow(r[c], P - 2, P)
                piv[c] = {k: v * inv % P for k, v in r.items()}
                break
    return len(piv)


def kernel_vector(rows, m):
    piv = {}
    for r in rows:
        r = {j: Fraction(1) for j in r}
        for c in sorted(piv):
            if c in r:
                f = r[c]
                for k, v in piv[c].items():
                    r[k] = r.get(k, 0) - f * v
                    if r[k] == 0:
                        del r[k]
        if r:
            c = min(r)
            inv = 1 / r[c]
            r = {k: v * inv for k, v in r.items()}
            for c2 in piv:
                if c in piv[c2]:
                    f = piv[c2][c]
                    for k, v in r.items():
                        piv[c2][k] = piv[c2].get(k, 0) - f * v
                        if piv[c2][k] == 0:
                            del piv[c2][k]
            piv[c] = r
    free = [j for j in range(m) if j not in piv]
    j0 = free[0]
    x = {j0: Fraction(1)}
    for c, r in piv.items():
        if j0 in r:
            x[c] = -r[j0]
    den = 1
    for v in x.values():
        den = den * v.denominator // gcd(den, v.denominator)
    return {j: int(v * den) for j, v in x.items()}


def s_uv(u, v, N):
    """Least size, with a certificate that the previous size fails."""
    T = traces(u, v, N)
    s = 1
    while True:
        cols, rows = system(T, s)
        if not cols or rank_mod_p(rows, len(cols)) == len(cols):
            break
        s += 1
    if s > 1:  # certify that s - 1 does not suffice
        cols, rows = system(T, s - 1)
        x = kernel_vector(rows, len(cols))
        for r in rows:
            assert sum(x.get(j, 0) for j in r) == 0
        assert any(x.values())
    return s


def main():
    for N, dmax in ((2, int(sys.argv[1]) if len(sys.argv) > 1 else 9),
                    (3, int(sys.argv[2]) if len(sys.argv) > 2 else 7)):
        K = 0
        out = []
        for d in range(1, dmax + 1):
            for u in range(d + 1):
                K = max(K, s_uv(u, d - u, N))
            out.append(K)
        print("N=%d  K(d) for d=1..%d:" % (N, dmax), out, flush=True)


if __name__ == "__main__":
    main()
