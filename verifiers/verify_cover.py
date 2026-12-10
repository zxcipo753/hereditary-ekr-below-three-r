"""Exact finite checks for the three-cover argument at rank four.

The real-exponent inequality is proved analytically. Integer comparisons check
its hypotheses and rational endpoint data. The final enumerations test all the
claimed local graph and Fano incidence configurations.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def subsets(labels, size):
    return [frozenset(s) for s in combinations(labels, size)]


def scalar_checks():
    for m, b_over_t, bound_over_t in [(8, Q(3, 2), Q(4)), (9, Q(1), Q(3))]:
        h = Q(3, m)
        # At these ratios the left density equals h and the red missing
        # density equals 1-h. This certifies equality at the right endpoint
        # with the exponent defined by (1-h)**alpha=h, without logarithms.
        check(b_over_t / bound_over_t == h, 'b_over_t / bound_over_t == h')
        check((b_over_t + 1) / bound_over_t == 1 - h, '(b_over_t + 1) / bound_over_t == 1 - h')
        check(h < (1 - h)**2, 'h < (1 - h)**2')
        check(1 / (1 / h - 2) == b_over_t, '1 / (1 / h - 2) == b_over_t')
    for rank in range(1, 5):
        for specified in (2, 3):
            ratio = Q(comb(rank - 1, specified - 1), comb(9, specified - 1))
            check(ratio <= {2: Q(1, 3), 3: Q(1, 12)}[specified], 'ratio <= {2: Q(1, 3), 3: Q(1, 12)}[specified]')
    check(comb(9, 3) == 84, 'comb(9, 3) == 84')
    check(4 / Q(1 - Q(1, 3)) == 6, '4 / Q(1 - Q(1, 3)) == 6')
    check(6 * Q(1, 12) == Q(1, 2), '6 * Q(1, 12) == Q(1, 2)')
    check(3 * Q(1, 12) == Q(1, 4), '3 * Q(1, 12) == Q(1, 4)')
    check(3**3 < 28, '3**3 < 28')
    check(Q(30, 2) + 5 * 3 == 30, 'Q(30, 2) + 5 * 3 == 30')
    check(Q(28, 4) + 5 * 3 < 28, 'Q(28, 4) + 5 * 3 < 28')
    print('Wu endpoint m=8: D/t<=4; m=9: D/t<=3; triple-degree ratios checked')


def check_host_trace(mu):
    p = set(range(mu - 2))
    z = min(p)
    q = p - {z}
    pairs = subsets(q, 2)
    triples = subsets(q, 3)
    by_triple = [sum(t.isdisjoint(e) for e in pairs) for t in triples]
    by_pair = [sum(t.isdisjoint(e) for t in triples) for e in pairs]
    ratio = Q(min(by_triple), max(by_pair))
    # A trace of size <=3 immediately forces these many holes on P.
    small_trace_holes = min(sum(e.isdisjoint(t) for e in subsets(p, 2))
                            for k in range(4) for t in subsets(p, k))
    check((ratio, small_trace_holes) == {10: (Q(3, 5), 10), 9: (Q(3, 4), 6)}[mu], '(ratio, small_trace_holes) == {10: (Q(3, 5), 10), 9: (Q(3, 4), 6)}[mu]')
    print(f'mu={mu}: all-internal miss-count ratio {ratio}; smaller trace holes >= {small_trace_holes}')


def matching_and_fano_checks():
    first = {frozenset((0, 1)), frozenset((2, 3))}
    candidates = [p for p in subsets(range(6), 2) if all(p & e for e in first)]
    matchings = []
    for size in range(2, len(candidates) + 1):
        for edges in combinations(candidates, size):
            if all(a.isdisjoint(b) for a, b in combinations(edges, 2)):
                matchings.append(set(edges))
    check(len(matchings) == 2, 'len(matchings) == 2')
    check(all(a & b for a in matchings[0] for b in matchings[1]), 'all(a & b for a in matchings[0] for b in matchings[1])')
    check(all(len(m) == 2 and frozenset.union(*m) == frozenset(range(4)) for m in matchings), 'all(len(m) == 2 and frozenset.union(*m) == frozenset(range(4)) for m in matchings)')
    colors = (4, 5, 6)
    lines = {frozenset(colors)}
    for c, matching in zip(colors, [first, *matchings]):
        lines.update(e | {c} for e in matching)
    check(len(lines) == 7, 'len(lines) == 7')
    check(all(len(a & b) == 1 for a, b in combinations(lines, 2)), 'all(len(a & b) == 1 for a, b in combinations(lines, 2))')
    hits = [sum(all(a & line for line in lines) for a in subsets(range(7), k)) for k in range(5)]
    check(hits == [0, 0, 0, 7, 28], 'hits == [0, 0, 0, 7, 28]')
    for k in range(5):
        for s in subsets(range(7), k):
            check(all(s & line for line in lines) == any(line <= s for line in lines), 'all(s & line for line in lines) == any(line <= s for line in lines)')
    print('two compatible perfect matchings after the first; Fano blocking traces by size:', hits)


def equality_example():
    level = subsets(range(8), 4)
    core = set(range(5))
    family = [s for s in level if len(s & core) >= 3]
    check(len(family) == max(sum(x in s for s in level) for x in range(8)) == 35, 'len(family) == max(sum(x in s for s in level) for x in range(8)) == 35')
    check(all(a & b for a, b in combinations(family, 2)), 'all(a & b for a, b in combinations(family, 2))')
    check(not any(all(p & s for s in family) for p in subsets(range(8), 2)), 'not any(all(p & s for s in family) for p in subsets(range(8), 2))')
    check(any(all(t & s for s in family) for t in subsets(range(8), 3)), 'any(all(t & s for s in family) for t in subsets(range(8), 3))')
    print('eight-point simplex: majority on five gives 35 members, maximum star 35, tau=3')


if __name__ == '__main__':
    scalar_checks()
    check_host_trace(10)
    check_host_trace(9)
    matching_and_fano_checks()
    equality_example()
