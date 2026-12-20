"""Ideal counts behind Theorems 2.2 and 3.1, on random and oscillating walks.

For a word, form its syllables (Section 2) and the order on them, and count the
order ideals. Checks:
  0 in D, m = min D+ :   #ideals <= (1 + n/m)^m                 (Theorem 2.2)
  D = {m, m+1, ...}  :   #ideals <= 4^m (n+1)                   (Theorem 3.1)
and reports the largest count found for D = {4,6,8,9,10,...} (m=4, m'=2)
and D = {3,6,7,8,...} (m=m'=3), against n^2 and n^3.
"""
import random
random.seed(7)


def syllables(heights, D):
    zero = 0 in D
    syl = []  # list of heights
    for h in heights:
        if not zero:
            for k in range(len(syl) - 1, -1, -1):
                if syl[k] == h:
                    break
                if abs(syl[k] - h) in D:
                    k = None
                    break
            else:
                k = None
            if k is not None:
                continue  # merged into syllable k
        syl.append(h)
    return syl


def count_ideals(syl, D):
    n = len(syl)
    pred = [0] * n
    for j in range(n):
        for i in range(j):
            if syl[i] == syl[j] or abs(syl[i] - syl[j]) in D:
                pred[j] |= 1 << i | pred[i]
    seen = {0}
    stack = [0]
    while stack:
        I = stack.pop()
        for j in range(n):
            if not I >> j & 1 and pred[j] & ~I == 0:
                J = I | 1 << j
                if J not in seen:
                    seen.add(J); stack.append(J)
    return len(seen)


def walk_heights(n, mode):
    h, out = 0, []
    if mode == 'random':
        for _ in range(n):
            if random.random() < 0.5:
                out.append(h); h += 1
            else:
                h -= 1; out.append(h)
    else:  # oscillate across a window of width w
        w = mode
        while len(out) < n:
            for _ in range(w):
                out.append(h); h += 1
            for _ in range(w):
                h -= 1; out.append(h)
    return out[:n]


def tail(m, B=200):
    return set(range(m, B))


def main():
    worst = {}
    for m in (1, 2, 3, 4):
        for zero in (True, False):
            D = tail(m) | ({0} if zero else set())
            for trial in range(400):
                n = random.randint(4, 26)
                mode = random.choice(['random', m, m + 1, 2 * m])
                syl = syllables(walk_heights(n, mode), D)
                k = len(syl)
                c = count_ideals(syl, D)
                if zero:
                    assert c <= (1 + k / m) ** m + 1e-9, (m, k, c)
                else:
                    assert c <= 4 ** m * (k + 1), (m, k, c)
    print("Theorem 2.2 and 3.1 bounds hold on all sampled walks")
    for name, D in (("{4,6,8,9,...}", {4, 6} | set(range(8, 200))),
                    ("{3,6,7,8,...}", {3} | set(range(6, 200)))):
        best = {}
        for trial in range(1500):
            n = random.randint(10, 40)
            mode = random.choice(['random', 2, 3, 4, 5, 6, 8])
            syl = syllables(walk_heights(n, mode), D)
            k = len(syl)
            c = count_ideals(syl, D)
            best[k] = max(best.get(k, 0), c)
        ks = sorted(best)
        print("D=%s  n: max #ideals (ratio to n^2, n^3)" % name)
        print("   " + "  ".join("%d:%d(%.2f,%.3f)" % (k, best[k], best[k] / k ** 2, best[k] / k ** 3)
                               for k in ks if k % 4 == 0))


if __name__ == "__main__":
    main()
