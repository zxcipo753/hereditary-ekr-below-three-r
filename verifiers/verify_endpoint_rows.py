"""Endpoint row and degree bounds at rank four, with integer arithmetic."""
from itertools import combinations
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def sets(n, rank):
    return [sum(1 << a for a in s) for s in combinations(range(n), rank)]


def graph_counts():
    # On six labels this includes the sharp nine-edge bipartite example.
    pairs = sets(6, 2)
    triples = sets(6, 3)
    avoids = {s: sum(1 << j for j, e in enumerate(pairs) if not (e & s))
              for s in pairs + triples}
    through = [sum(1 << j for j, e in enumerate(pairs) if e & (1 << v))
               for v in range(6)]
    for graph in range(1 << len(pairs)):
        m = bin(graph).count('1')
        if m < 5 or any(bin(graph & t).count('1') > 4 for t in through):
            continue
        two = sum(not (graph & avoids[s]) for s in pairs)
        check(two <= (2 if m == 5 else 1 if m <= 8 else 0), 'two <= (2 if m == 5 else 1 if m <= 8 else 0)')
        if m >= 9:
            check(sum(not (graph & avoids[s]) for s in triples) <= 2, 'sum(not (graph & avoids[s]) for s in triples) <= 2')

    # Record every possible overlap pattern of two triples and two centres.
    # Relabel the board by its intersection with the at most eight labels.
    for overlap in range(3):
        x, y = 6, 7
        q = set(range(3))
        r = set(range(overlap)) | set(range(3, 6-overlap))
        defects = [frozenset(t | {v}) for t in (q, r) for v in (x, y)]
        for k in range(1,5):
            for selection in combinations(defects, k):
                for i in range(7):
                    for common in combinations(range(8), i):
                        board = set(common) | set(range(8, 14-i))
                        holes = sum(any(a.isdisjoint(pair) for a in selection)
                                    for pair in combinations(board, 2))
                        check(holes >= k, 'holes >= k')

    # The three possible incidence types for a third two-cover.
    for third, bound in (({0,2}, 12), ({0,4}, 10), ({4,5}, 8)):
        cover = [{0,1}, {2,3}, third]
        allowed = [set(s) for s in combinations(range(10),3)
                   if all(set(s) & p for p in cover)]
        if bound == 12:
            check(all(any(p <= s for p in ({0,2},{0,3},{1,2})) for s in allowed), 'all(any(p <= s for p in ({0,2},{0,3},{1,2})) for s in allowed)')
        elif bound == 10:
            check(all({0,2} <= s or {0,3} <= s or
                       s in ({1,2,4},{1,3,4}) for s in allowed), 'all({0,2} <= s or {0,3} <= s or s in ({1,2,4},{1,3,4}) for s in allowed)')
        else:
            check(len(allowed) == 8, 'len(allowed) == 8')

    remaining = [(a,b,d) for a in range(9) for b in range(9) for d in range(5)
                 if a+b+d >= 18]
    check(all(d >= 3 or (a,b,d) == (8,8,2) for a,b,d in remaining), 'all(d >= 3 or (a,b,d) == (8,8,2) for a,b,d in remaining)')
    check(all(d < 3 or max(a,b) >= 7 for a,b,d in remaining), 'all(d < 3 or max(a,b) >= 7 for a,b,d in remaining)')


def numeric_cap(row):
    best = (0,0,0,0)
    for e in range(1,(12 if row == 1 else 17) + 1):
        if row == 1:
            two = 4 if e <= 4 else 2 if e == 5 else 1 if e <= 8 else 0
            cmax = (3*(e-1) + 5*two)//2
            if e <= 4:
                cmax = max(cmax,4*(e-1))
        else:
            h = 9 if e <= 10 else 6 if e <= 13 else 2 if e <= 16 else 1
            cmax = (e-1+3*h)//2
        for c in range(cmax+1):
            for b in range(1,3*(e+c-1)+1):
                upper_power = (b+e+c-1)**56
                power_b = b**37
                lo, hi = 0, 7*(b+e)-7
                while lo < hi:
                    mid = (lo+hi+1)//2
                    if mid**19*power_b <= upper_power:
                        lo = mid
                    else:
                        hi = mid-1
                n = lo+1
                if n >= 2*b+c+e:
                    best = max(best,(n,e,c,b))
    return best


if __name__ == '__main__':
    graph_counts()
    check(3**37 * 7**19 < 4**56, '3**37 * 7**19 < 4**56')
    check(numeric_cap(1) == (232,12,16,22), 'numeric_cap(1) == (232,12,16,22)')
    check(numeric_cap(2) == (235,17,9,18), 'numeric_cap(2) == (235,17,9,18)')
    check(7*27-6 == 183, '7*27-6 == 183')
    check(3*(1 + 3*234//comb(6,2)) == 141, '3*(1 + 3*234//comb(6,2)) == 141')
    print('All six-label graphs and two-tail board patterns passed; row bounds 232, 235 and 183.')
    print('Every prospective strict violation has at most 235 selections and a pure host on at most 141 labels.')
