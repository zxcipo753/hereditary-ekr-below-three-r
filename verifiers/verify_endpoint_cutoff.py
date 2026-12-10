"""Exact numerical and finite geometry checks for the uniform rank-four endpoint cutoff."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def simplex_events():
    defects = [frozenset(t) for t in combinations(range(7), 4)]
    triples = [frozenset(t) for t in combinations(range(7), 3)]
    for a, b in combinations(defects, 2):
        check(sum(bool(t & a) and bool(t & b) for t in triples) == 33, 'sum(bool(t & a) and bool(t & b) for t in triples) == 33')
    edges = [frozenset(t) for t in combinations(range(6), 2)]
    for d in (2, 3):
        check(sum(not p.isdisjoint(range(d)) for p in edges) == {2: 9, 3: 12}[d], 'sum(not p.isdisjoint(range(d)) for p in edges) == {2: 9, 3: 12}[d]')
    # In a six-label pair link, two distinct defective four-sets either
    # have distinct internal four-traces or have a trace of size at most 3.
    internal = [set(t) for t in combinations(range(6), 4)]
    check(all(sum(p.isdisjoint(a) or p.isdisjoint(b) for p in edges) >= 2
               for a, b in combinations(internal, 2)), 'all(sum(p.isdisjoint(a) or p.isdisjoint(b) for p in edges) >= 2 for a, b in combinations(internal, 2))')
    print('full-simplex triple and edge avoidance counts checked')


def ranges():
    check(Q(3, 7)**2 <= Q(4, 7)**3, 'Q(3, 7)**2 <= Q(4, 7)**3')
    possibilities = []
    for e in range(1, 25):
        h = 9 if e <= 14 else 3 if e <= 16 else 1
        c = (e - 1 + 3*h) // 2
        check(e + c <= 37, 'e + c <= 37')
        possibilities.append((e, c))
    for e in range(1, 26):
        c = (e-1) // 2
        check(e + c <= 37, 'e + c <= 37')
        possibilities.append((e, c))
    for e in range(1, 13):
        c = (3*(e-1) + 20) // 2
        check(c + e <= 38, 'c + e <= 38')
        possibilities.append((e, c))
    for e in (3, 4):
        c = 4*(e-1)
        check(c + e <= 16, 'c + e <= 16')
        possibilities.append((e, c))
    potential = []
    for e, maximum_c in possibilities:
        for c in range(maximum_c+1):
            s = e+c
            for b in range(1, 3*s+1):
                # N is integral, and the second ambient-star bound is strict.
                bound = min((b+s)**3 // b**2, (35*(b+e)-1) // 2)
                potential.append(bound)
    check(max(potential) == 676, 'max(potential) == 676')
    check(Q(35*28, 2) == 490, 'Q(35*28, 2) == 490')
    check(max(Q(27, 2), Q(64, 9)) * 38 == 513, 'max(Q(27, 2), Q(64, 9)) * 38 == 513')
    check(Q(35, 2)*(12+19) < 543, 'Q(35, 2)*(12+19) < 543')
    check(max(Q(1331, 72), Q(64, 9))*37 == Q(49247, 72) < 684, 'max(Q(1331, 72), Q(64, 9))*37 == Q(49247, 72) < 684')
    check(Q(35, 2)*(25+Q(111, 8)) < 681, 'Q(35, 2)*(25+Q(111, 8)) < 681')
    print('scalar endpoint split gives 683; exact integer optimization gives 676')


if __name__ == '__main__':
    simplex_events()
    ranges()
