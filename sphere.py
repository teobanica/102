"""Theorem 10.4 (sphere embedding) in low degree, over F_p (N=2, or N from NCOORD).

For several Arf sets D we compare, in degrees <= d:
  lower bound: rank of the images of the words in the graph product model
               G_Z[t,t^-1]_T, computed with the graph product normal form
               (Lemma 6.1) and the site bases of Section 11;
  upper bound: dim of P_D,<=d modulo the part of the sphere ideal generated in
               degree <= dT (u r v with |u|+|v|+2 <= dT), computed in the trace
               basis of P_D (Proposition 1.2).
Equality proves that B_D -> G_Z[t,t^-1]_T is injective on degree <= d (over F_p),
and that the truncated generation already gives the whole ideal there.
"""
import itertools, sys

P = 1000003
import os
N = int(os.environ.get("NCOORD", "2"))
LET = [(1, i) for i in range(N)] + [(-1, i) for i in range(N)]


def make_D(name, bound=40):
    tbl = {
        'empty': set(), 'zero': {0},
        'N': set(range(1, bound)), 'N0': set(range(0, bound)),
        'tail2': set(range(2, bound)), 'zero+tail2': {0} | set(range(2, bound)),
        'even': set(range(2, bound, 2)), 'zero+even': set(range(0, bound, 2)),
        'tail3': set(range(3, bound)), '2+tail4': {2} | set(range(4, bound)),
    }
    return tbl[name]


def sites(word):
    """word -> list of (height, kind, label) ; kind 'a' up, 'b' down."""
    h, out = 0, []
    for s, i in word:
        if s > 0:
            out.append((h, 'a', i)); h += 1
        else:
            h -= 1; out.append((h, 'b', i))
    return out, h


def lexmin(items, commute):
    items = list(items)
    out = []
    used = [False] * len(items)
    for _ in range(len(items)):
        best = None
        for i, it in enumerate(items):
            if used[i]:
                continue
            ok = all(used[j] or commute(items[j], it) for j in range(i))
            if ok and (best is None or it < items[best]):
                best = i
        used[best] = True
        out.append(items[best])
    return tuple(out)


# ---------------- affine trace basis ----------------
def trace_key(word, D):
    seq, disp = sites(word)
    comm = lambda u, v: abs(u[0] - v[0]) not in D
    return (disp, lexmin(seq, comm))


# ---------------- site algebras ----------------
ORDER = {('a', 0): 4, ('b', 1): 3, ('a', 1): 2, ('b', 0): 1}  # a1 > b2 > a2 > b1


def site_reduce_free(w):
    """w tuple of (kind,label); returns dict word->coeff in basis avoiding a1b1, b2a2."""
    res = {}
    stack = [(w, 1)]
    while stack:
        w, c = stack.pop()
        for k in range(len(w) - 1):
            if w[k] == ('a', 0) and w[k + 1] == ('b', 0):
                pre, post = w[:k], w[k + 2:]
                stack.append((pre + post, c))
                for i in range(1, N):
                    stack.append((pre + (('a', i), ('b', i)) + post, -c))
                break
            if w[k] == ('b', 1) and w[k + 1] == ('a', 1):
                pre, post = w[:k], w[k + 2:]
                stack.append((pre + post, c))
                for i in range(N):
                    if i != 1:
                        stack.append((pre + (('b', i), ('a', i)) + post, -c))
                break
        else:
            res[w] = (res.get(w, 0) + c) % P
    return {k: v for k, v in res.items() if v}


def site_reduce_comm(w):
    res = {}
    stack = [(tuple(sorted(w)), 1)]
    while stack:
        w, c = stack.pop()
        if ('a', 0) in w and ('b', 0) in w:
            l = list(w); l.remove(('a', 0)); l.remove(('b', 0))
            stack.append((tuple(sorted(l)), c))
            for i in range(1, N):
                stack.append((tuple(sorted(l + [('a', i), ('b', i)])), -c))
        else:
            res[w] = (res.get(w, 0) + c) % P
    return {k: v for k, v in res.items() if v}


# ---------------- graph product normal form ----------------
class GP:
    def __init__(self, D):
        self.D = D
        self.red = site_reduce_free if 0 in D else site_reduce_comm
        self.cache = {}

    def dep(self, h, k):  # distinct heights not commuting
        return h != k and abs(h - k) in self.D

    def normalize(self, seq):
        """seq: tuple of syllables (h, word). returns dict canonical->coeff."""
        if seq in self.cache:
            return self.cache[seq]
        out = {}
        # 1. site reduction of each syllable
        for k, (h, w) in enumerate(seq):
            r = self.red(w)
            if not (len(r) == 1 and r.get(w) == 1):
                for w2, c in r.items():
                    new = seq[:k] + ((h, w2),) + seq[k + 1:] if w2 else seq[:k] + seq[k + 1:]
                    for key, c2 in self.normalize(new).items():
                        out[key] = (out.get(key, 0) + c * c2) % P
                out = {a: b for a, b in out.items() if b}
                self.cache[seq] = out
                return out
        # 2. merge a pair at the same height
        for i in range(len(seq)):
            h = seq[i][0]
            for j in range(i + 1, len(seq)):
                k = seq[j][0]
                if k == h:
                    new = seq[:i] + ((h, seq[i][1] + seq[j][1]),) + seq[i + 1:j] + seq[j + 1:]
                    out = self.normalize(new)
                    self.cache[seq] = out
                    return out
                if self.dep(h, k):
                    break
        # 3. reduced: canonical lex-min linear extension
        comm = lambda u, v: u[0] != v[0] and not self.dep(u[0], v[0])
        key = lexmin(seq, comm)
        out = {key: 1}
        self.cache[seq] = out
        return out

    def image(self, word):
        seq, disp = sites(word)
        return {(disp, k): c for k, c in self.normalize(tuple((h, ((t, i),)) for h, t, i in seq)).items()}


# ---------------- linear algebra mod P ----------------
def echelon(rows, colkey):
    """rows: list of dict col->coeff. returns list of (pivot, row) reduced."""
    piv = {}
    for r in rows:
        r = dict(r)
        while r:
            c = min(r, key=colkey)
            if c in piv:
                pr = piv[c]
                f = r[c]
                for k, v in pr.items():
                    r[k] = (r.get(k, 0) - f * v) % P
                    if r[k] == 0:
                        del r[k]
            else:
                inv = pow(r[c], P - 2, P)
                r = {k: v * inv % P for k, v in r.items()}
                piv[c] = r
                break
    return piv


def words_upto(n):
    for L in range(n + 1):
        yield from itertools.product(LET, repeat=L)


def run(name, d, dT):
    D = make_D(name)
    # trace basis of P_D in degree <= dT
    rep = {}
    for w in words_upto(dT):
        k = trace_key(w, D)
        rep.setdefault(k, w)
    deg = {k: len(w) for k, w in rep.items()}
    low = [k for k in rep if deg[k] <= d]
    # truncated ideal
    rel = []
    for L in range(dT - 1):
        for u in words_upto(L):
            for v in words_upto(L - len(u)):
                if len(u) + len(v) != L:
                    continue
                for first in (1, -1):
                    r = {}
                    k = trace_key(u + v, D)
                    r[k] = (r.get(k, 0) - 1) % P
                    for i in range(N):
                        mid = ((first, i), (-first, i))
                        k = trace_key(u + mid + v, D)
                        r[k] = (r.get(k, 0) + 1) % P
                    rel.append({a: b for a, b in r.items() if b})
    order = {k: (-deg[k], str(k)) for k in rep}
    piv = echelon(rel, lambda c: order[c])
    inter = sum(1 for c in piv if deg[c] <= d)
    upper = len(low) - inter
    # image in graph product model
    gp = GP(D)
    imgs = [gp.image(rep[k]) for k in low]
    ipiv = echelon(imgs, lambda c: str(c))
    lower = len(ipiv)
    return len(low), upper, lower


if __name__ == "__main__":
    d, dT = (4, 6) if len(sys.argv) < 3 else (int(sys.argv[1]), int(sys.argv[2]))
    ok = True
    names = sys.argv[3:] or ['empty', 'zero', 'N', 'N0', 'tail2', 'zero+tail2', 'even', 'zero+even', 'tail3', '2+tail4']
    print('N =', N)
    for name in names:
        n, up, lo = run(name, d, dT)
        print("D=%-11s traces<=%d: %5d   B_D upper (dT=%d): %5d   image rank: %5d   %s"
              % (name, d, n, dT, up, lo, "equal" if up == lo else "GAP"))
        ok &= (up == lo)
    print("All equal." if ok else "Some gaps.")
