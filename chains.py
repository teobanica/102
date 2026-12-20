"""Exceptional affine space D={0}, N=2: independent checks of Section 4.

1. The minimax formula of Theorem 5.1, recomputed from the tensor dimensions of
   Theorem 4.2 (vertex h has dimension prod_{j<h} F_j * prod_{j>=h} E_j), compared
   with the closed form of Corollary 5.2 through degree 22.
2. Random tensor chains (Theorem 4.2, converse) satisfy every relation of J_{0}
   through degree 6: words with equal per-height step sequences agree.
3. For the extremal segment in each degree d=3..8, the witness polynomial of
   Theorem 5.1 survives on a generic chain of size W and vanishes on generic chains
   of every shape of total size < W (and on scalar cycles), as predicted.
"""
import itertools, random
import numpy as np

rng = np.random.default_rng(1)

# ---------- 1. minimax formula --------------------------------------------
def edge_dims(L, middle, R, orient):
    """list of (E_j, F_j) = (dim on left vertex side, dim on right vertex side)."""
    out = [(1, 2)] * L
    k = 0
    for c in middle:
        if c == 1:
            out.append((1, 1))
        else:
            out.append((2, 1) if orient[k] else (1, 2)); k += 1
    return out + [(2, 1)] * R


def total(dims):
    l = len(dims)
    s = 0
    for h in range(l + 1):
        w = 1
        for j, (e, f) in enumerate(dims):
            w *= f if j < h else e
        s += w
    return s


def W(L, middle, R):
    n3 = middle.count(3)
    return min(total(edge_dims(L, middle, R, o)) for o in itertools.product((0, 1), repeat=n3))


def middles(budget):
    yield ()
    for c in (1, 3):
        if c <= budget:
            for m in middles(budget - c):
                yield (c,) + m


def K_formula(d):
    best = d
    arg = None
    for L in range(d // 4 + 1):
        for R in range(L, (d - 4 * L) // 4 + 1):
            for mid in middles(d - 4 * (L + R)):
                if L + R == 0 and 3 not in mid:
                    continue
                w = W(L, mid, R)
                if w > best or (w == best and arg is None and w >= d):
                    best, arg = w, (L, mid, R)
    return best, arg


def closed(d):
    if d <= 4:
        return d
    t, r = divmod(d - 2, 4); k = r + 2
    A, B = 2 ** (t // 2), 2 ** (t - t // 2)
    return (k + 3) * 2 ** t - A - B if k <= 4 else 9 * 2 ** t - A - 2 * B


# ---------- chain points ----------------------------------------------------
def chain_point(dims, N=2):
    """dims = [(E_j,F_j)], returns x_1..x_N as dense matrices on sum_h K_h."""
    l = len(dims)
    vdims = []
    for h in range(l + 1):
        fac = [dims[j][1] if j < h else dims[j][0] for j in range(l)]
        vdims.append(fac)
    sizes = [int(np.prod(f)) if f else 1 for f in vdims]
    off = np.concatenate([[0], np.cumsum(sizes)])
    n = off[-1]
    xs = []
    for i in range(N):
        X = np.zeros((n, n), complex)
        for h in range(l):
            e, f = dims[h]
            a = rng.normal(size=(e, f)) + 1j * rng.normal(size=(e, f))
            # operator K_{h+1} -> K_h acting by a on factor h
            left = int(np.prod([dims[j][1] for j in range(h)])) if h else 1
            right = int(np.prod([dims[j][0] for j in range(h + 1, l)])) if h + 1 < l else 1
            blk = np.kron(np.kron(np.eye(left), a), np.eye(right))
            X[off[h]:off[h + 1], off[h + 1]:off[h + 2]] = blk
        xs.append(X)
    return xs, n


def evaluate(word, xs):
    n = xs[0].shape[0]
    M = np.eye(n, dtype=complex)
    for (s, i) in word:
        M = M @ (xs[i] if s > 0 else xs[i].conj().T)
    return M


def key(word):
    h, seqs = 0, {}
    for (s, i) in word:
        ht = h if s > 0 else h - 1
        seqs.setdefault(ht, []).append((s, i))
        h += s
    return tuple(sorted((k, tuple(v)) for k, v in seqs.items()))


def check_relations(dims, deg=6):
    xs, n = chain_point(dims)
    letters = [(s, i) for s in (1, -1) for i in range(2)]
    groups = {}
    for L in range(1, deg + 1):
        for w in itertools.product(letters, repeat=L):
            groups.setdefault(key(w), []).append(w)
    worst = 0.0
    for ws in groups.values():
        if len(ws) > 1:
            v0 = evaluate(ws[0], xs)
            for w in ws[1:]:
                worst = max(worst, np.abs(evaluate(w, xs) - v0).max())
    return worst, sum(len(v) > 1 for v in groups.values())


# ---------- witness polynomials ------------------------------------------
def witness(L, middle, R):
    """Expand the polynomial of Theorem 5.1 as a list of (coefficient, word)."""
    # each item: list of alternatives (sign, labels) for a group of visits
    steps = []  # (edge index, direction) in walk order
    # vertices: left tail -L..-1 (edges -L..-1), middle edges 0..b-1, right tail b..b+R-1
    b = len(middle)
    for _ in range(2):
        for e in range(-1, -L - 1, -1):
            steps.append((e, -1))
        for e in range(-L, 0):
            steps.append((e, +1))
    for e, c in enumerate(middle):
        steps += [(e, +1)] if c == 1 else [(e, +1), (e, -1), (e, +1)]
    for _ in range(2):
        for e in range(b, b + R):
            steps.append((e, +1))
        for e in range(b + R - 1, b - 1, -1):
            steps.append((e, -1))
    edges = sorted(set(e for e, _ in steps))
    local = {}
    for e in edges:
        t = sum(1 for x in steps if x[0] == e)
        local[e] = {1: [(1, (0,))], 3: [(1, (0, 0, 1)), (-1, (1, 0, 0))],
                    4: [(1, (0, 0, 1, 1)), (-1, (1, 1, 0, 0))]}[t]
    terms = []
    for choice in itertools.product(*[local[e] for e in edges]):
        sign = 1
        lab = {}
        for e, (s, labs) in zip(edges, choice):
            sign *= s; lab[e] = list(labs)
        cnt = {e: 0 for e in edges}
        word = []
        for e, dr in steps:
            word.append((dr, lab[e][cnt[e]])); cnt[e] += 1
        terms.append((sign, tuple(word)))
    return terms


def eval_poly(terms, xs):
    return sum(c * evaluate(w, xs) for c, w in terms)


def shapes(maxtot, maxlen=12, maxdim=4):
    """all chain shapes (lists of (E,F)) with total dimension <= maxtot."""
    out = []

    def rec(dims):
        if dims:
            out.append(list(dims))
        if len(dims) >= maxlen:
            return
        for e in range(1, maxdim + 1):
            for f in range(1, maxdim + 1):
                nd = dims + [(e, f)]
                if total(nd) <= maxtot:
                    rec(nd)
    rec([])
    return out


def main():
    for d in range(1, 23):
        assert K_formula(d)[0] == closed(d), d
    print("minimax = closed form for d <= 22:", [closed(d) for d in range(1, 23)])

    worst = 0
    for dims in ([(1, 2)], [(2, 1), (1, 2)], [(2, 2), (1, 1), (2, 1)], [(2, 3), (3, 1)]):
        w, g = check_relations(dims)
        worst = max(worst, w)
    print("tensor chains satisfy all J_{0} relations through degree 6, max error %.1e" % worst)
    assert worst < 1e-8

    for d in range(3, 10):
        Wd, (L, mid, R) = K_formula(d)
        terms = witness(L, mid, R)
        assert len(terms) and sum(len(w) for _, w in terms[:1]) == d
        # nonzero on a generic chain of size W in the optimal orientation
        n3 = mid.count(3)
        o = min(itertools.product((0, 1), repeat=n3), key=lambda o: total(edge_dims(L, mid, R, o)))
        dims = edge_dims(L, mid, R, o)
        xs, n = chain_point(dims)
        assert n == Wd and np.abs(eval_poly(terms, xs)).max() > 1e-6
        # vanishes on all smaller chains and on cycles
        cnt = 0
        for sh in shapes(Wd - 1, maxdim=max(1, Wd - 2)):
            xs, n = chain_point(sh)
            v = np.abs(eval_poly(terms, xs)).max() / (1 + max(np.abs(x).max() for x in xs)) ** d
            assert v < 1e-8, (d, sh, v)
            cnt += 1
        for n in range(1, Wd + 2):
            S = np.roll(np.eye(n), 1, axis=1)
            xs = [np.diag(rng.normal(size=n) + 1j * rng.normal(size=n)) @ S for _ in range(2)]
            assert np.abs(eval_poly(terms, xs)).max() < 1e-8
        print("d=%d  K=%d  segment L=%d middle=%s R=%d: survives in size %d, vanishes on %d smaller chain shapes and on cycles"
              % (d, Wd, L, mid, R, Wd, cnt))
    print("All checks passed.")


if __name__ == "__main__":
    main()
