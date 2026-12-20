"""Small exhaustive checks of the affine trace tests and colored walks."""

from collections import defaultdict
from functools import lru_cache
from itertools import product


LIMIT = 6


def words():
    """The signs of the labels indicate up and down steps."""
    buckets = defaultdict(list)
    for n in range(1, LIMIT + 1):
        for letters in product((1, -1, 2, -2), repeat=n):
            h, events = 0, []
            for letter in letters:
                k = h + (1 if letter > 0 else -1)
                events.append((min(h, k), letter))
                h = k
            buckets[tuple(sorted(events))].append(tuple(events))
    return list(buckets.values())


def matching(a, b, forbidden):
    """Test the definition directly by matching directed labeled steps."""
    def extend(chosen):
        i = len(chosen)
        if i == len(a):
            return True
        for j, event in enumerate(b):
            if a[i] != event or j in chosen:
                continue
            if any(k > j and abs(event[0] - b[k][0]) in forbidden
                   for k in chosen):
                continue
            if extend(chosen + (j,)):
                return True
        return False

    return extend(())


def syllables(events, forbidden):
    blocks = []
    for h, label in events:
        for i in reversed(range(len(blocks))):
            k, letters = blocks[i]
            if abs(h-k) in forbidden:
                blocks.append((h, (label,)))
                break
            if k == h:
                blocks[i] = (h, tuple(sorted(letters + (label,))))
                break
        else:
            blocks.append((h, (label,)))
    return tuple(blocks)


@lru_cache(None)
def toggles(heights, forbidden):
    """Represent an ideal by the bit mask of its selected occurrences."""
    r = len(heights)
    before = [sum(1 << j for j in range(i)
                  if heights[j] == h or abs(heights[j]-h) in forbidden)
              for i, h in enumerate(heights)]
    ideals = {s for s in range(1 << r)
              if all(not (s >> i & 1) or not (before[i] & ~s) for i in range(r))}
    moves = {s: [i for i in range(r) if s ^ (1 << i) in ideals] for s in ideals}
    for s, available in moves.items():
        for i in available:
            neighbor = s ^ (1 << i)
            for j in range(r):
                if i == j:
                    continue
                distance = abs(heights[i]-heights[j])
                if distance not in forbidden:
                    if distance == 0:
                        assert j not in available
                    else:
                        # Both orientations of j have unchanged eligibility.
                        assert (j in available) == (j in moves[neighbor])
    positive = forbidden - {0}
    if positive:
        m = min(positive)
        assert len(ideals) * m**m <= (m+r)**m
        if 0 not in forbidden:
            states = {(s, h) for s, available in moves.items()
                      for i in available for h in (heights[i], heights[i]+1)}
            assert len(states) <= 4*m*len(ideals)
            if positive == set(range(m, LIMIT+1)):
                assert len(ideals) <= (r+1)*4**m
    return moves


def reaches(target, source, forbidden):
    """Test the extreme entry for the marked monomial of the target.

    At equal length every factor must add a syllable. In the projection
    case each such entry has the same factor 1/2, which can be omitted.
    """
    moves = toggles(tuple(h for h, _ in target), forbidden)
    assert len(source) <= len(target)
    current = {0}
    for block in source:
        current = {s | (1 << i) for s in current for i in moves[s]
                   if not (s >> i & 1) and target[i] == block}
    return (1 << len(target))-1 in current


def trace_checks():
    buckets = words()
    total = sum(map(len, buckets))
    print("Nonempty signed words checked per forbidden set", total)
    for name, positive in (("empty", set()), ("tail 1", set(range(1, LIMIT+1))),
                           ("tail 2", set(range(2, LIMIT+1))),
                           ("tail 3", set(range(3, LIMIT+1))),
                           ("even", set(range(2, LIMIT+1, 2))),
                           ("2 plus tail 4", {2} | set(range(4, LIMIT+1)))):
        for zero in (False, True):
            forbidden = frozenset(positive | ({0} if zero else set()))
            tests = matches = 0
            for group in buckets:
                reduced = [syllables(a, forbidden) for a in group]
                for i, a in enumerate(group):
                    for j, b in enumerate(group):
                        if len(reduced[i]) < len(reduced[j]):
                            continue
                        value = reaches(reduced[i], reduced[j], forbidden)
                        assert value == matching(a, b, forbidden), (name, zero, a, b)
                        tests += 1
                        matches += value
            print(name, "zero forbidden", zero, "ordered pairs", tests, "matches", matches)


def trip_walk(colors, first_right):
    # Compress maximal constant runs, then expand each traversed run.
    ends = [0] + [j for j in range(1, len(colors)) if colors[j-1] != colors[j]]
    ends.append(len(colors))
    r = (len(ends)-1)//2
    path = []
    for j in range(1, 2*r+1):
        right = (j % 2 == 1) == first_right
        sign = 1 if right else -1
        length = min(j, 2*r+1-j)
        lo, hi = sorted((ends[r], ends[r+sign*length]))
        outward = list(range(lo, hi))
        if not right:
            outward.reverse()
        for direction, edges in ((sign, outward), (-sign, outward[::-1])):
            for h in edges:
                marked = length == r and colors[h] == int(right)
                path.append((h, direction, marked, j))
    return path


def colors_check():
    count = 0
    for n in range(2, 13):
        for interior in product((0, 1), repeat=n-2):
            colors = (0,) + interior + (1,)
            first, second = [trip_walk(colors, side) for side in (True, False)]
            assert [a[2] for a in first if a[0] in (0, n-1)] == [True]*4
            assert [a[0] for a in first if a[0] in (0, n-1)] == [
                a[0] for a in second if a[0] in (0, n-1)][::-1]
            for color in (0, 1):
                u, v = [[a for a in path if colors[a[0]] == color]
                        for path in (first, second)]
                assert [a[:3] for a in u] == [a[:3] for a in v]
                # Dummy pairs share one label for their trip and edge.
                # Matching the color lists must preserve the paired visits.
                f, g = {}, {}
                for (h, _, marked, j), (_, _, _, k) in zip(u, v):
                    if not marked:
                        assert f.setdefault((j, h), k) == k
                        assert g.setdefault((k, h), j) == j
            count += 1
    print("Two-color lists checked", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without optimization to enable assertions.")
    trace_checks()
    colors_check()
    print("All checks passed.")
