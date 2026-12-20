"""Finite minimax calculation for the exceptional affine space."""

from itertools import combinations
from math import prod


LIMIT = 24


def middle_words(budget, prefix=()):
    """Yield every ordered middle of cost at most budget."""
    yield prefix
    for cost in (1, 3):
        if cost <= budget:
            yield from middle_words(budget - cost, prefix + (cost,))


def edge_dimensions(left, middle, right, heavy_left):
    """The pair for an edge is (dimension on its left, on its right)."""
    return ([(1, 2)] * left
            + [(1, 1) if m == 1 else (2, 1) if i in heavy_left else (1, 2)
               for i, m in enumerate(middle)]
            + [(2, 1)] * right)


def total_weight(edges):
    """Update the side product crossing one edge at a time."""
    w = prod(a for a, _ in edges)
    total = w
    for a, b in edges:
        assert w % a == 0
        w = (w // a) * b
        total += w
    return total


def weight(left, middle, right):
    """Check all orientations, plus a separate ordered choice at fixed count."""
    sites = [i for i, m in enumerate(middle) if m == 3]
    optima = []
    for count in range(len(sites) + 1):
        ordered = total_weight(edge_dimensions(left, middle, right, sites[:count]))
        best = min(total_weight(edge_dimensions(left, middle, right, chosen))
                   for chosen in combinations(sites, count))
        # Moving a left-heavy edge before a right-heavy one can only reduce
        # the intervening weights, leaving all other vertex weights alone.
        assert best == ordered
        optima.append(best)
    return min(optima)


def closed_form(d):
    """The formula of the corollary, with 2 <= k <= 5."""
    if d <= 4:
        return d
    t, r = divmod(d - 2, 4)
    k = r + 2
    a = 2 ** (t // 2)
    b = 2 ** (t - t // 2)
    if k == 5:
        return 9 * 2 ** t - a - 2 * b
    return (k + 3) * 2 ** t - a - b


def table(limit):
    best = list(range(limit + 1))
    segments = orientations = 0
    for left in range(limit // 4 + 1):
        for right in range(limit // 4 - left + 1):
            tail_cost = 4 * (left + right)
            for middle in middle_words(limit - tail_cost):
                if not tail_cost and 3 not in middle:
                    continue
                cost = tail_cost + sum(middle)
                best[cost] = max(best[cost], weight(left, middle, right))
                segments += 1
                orientations += 2 ** middle.count(3)
    for d in range(1, limit + 1):
        best[d] = max(best[d-1], best[d])
    return best[1:], segments, orientations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without optimization to enable assertions.")
    values, segments, orientations = table(LIMIT)
    assert values == [closed_form(d) for d in range(1, LIMIT + 1)]
    assert values == [1, 2, 3, 4, 6, 7, 9, 11, 13, 16, 20, 24,
                      30, 34, 42, 50, 62, 72, 88, 104, 132, 148, 180, 212]
    print("Segments checked", segments)
    print("Orientations checked", orientations)
    for start in range(0, LIMIT, 12):
        print("d    ", " ".join(f"{d:3}" for d in range(start+1, start+13)))
        print("K(d) ", " ".join(f"{v:3}" for v in values[start:start+12]))
