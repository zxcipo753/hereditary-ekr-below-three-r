"""Eight-point hosting calculations. Python 3.8+, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def star_gains():
    bounds = []
    for k in range(1, 6):
        pair = 70 - choose(k-1, 3)
        check(pair + 15 > 74, 'pair + 15 > 74')
        for a, b in product(range(1, 8), repeat=2):
            t = a+b-8
            if 1 <= t <= k and a-t <= 8-k and b-t <= 8-k:
                bounds.append(pair+35-choose(a-1, 3)-choose(b-1, 3)+choose(t-1, 3))
    check(min(bounds) == 75, 'min(bounds) == 75')


def weighted_traces(k):
    traces = [a for a in range(1, 1 << k) if 1 <= bin(a).count('1') <= 3]
    weights = [choose(8-k, 4-bin(a).count('1')) for a in traces]
    neighbors = [sum(1 << j for j, b in enumerate(traces) if a & b) for a in traces]

    @lru_cache(None)
    def best(pool):
        if not pool:
            return 0
        bit = pool & -pool
        i = bit.bit_length()-1
        rest = pool ^ bit
        return max(best(rest), weights[i]+best(rest & neighbors[i]))

    return best((1 << len(traces))-1)


def partitions():
    ground = frozenset(range(12))
    blocks = [frozenset(range(j, j+4)) for j in (0, 4, 8)]
    coverage = Counter()

    def record(parts, mass):
        check(sum(map(len, parts)) == 12 and frozenset.union(*parts) == ground, 'sum(map(len, parts)) == 12 and frozenset.union(*parts) == ground')
        for face in parts:
            coverage[face] += mass

    # A common integer scale of twelve makes each atom below integral.
    record(blocks, 12)
    for step in (1, -1):
        for tips in product(*blocks):
            record([(block-{tips[i]}) | {tips[(i+step) % 3]} for i, block in enumerate(blocks)], 3)
    halves = [[frozenset(s) for s in combinations(block, 2)] for block in blocks]
    for picks in product(*halves):
        record([picks[i] | (blocks[(i+1) % 3]-picks[(i+1) % 3]) for i in range(3)], 2)
    check(len(coverage) == 207 and set(coverage.values()) == {12}, 'len(coverage) == 207 and set(coverage.values()) == {12}')
    check(1+2*16+36 == 69, '1+2*16+36 == 69')
    check(13*11-69 == 74 and 13*10-69 == 61, '13*11-69 == 74 and 13*10-69 == 61')
    check(61 < 60+5 and 48 < 50, '61 < 60+5 and 48 < 50')
    check(52+5 < 20+3*15 and 20+4*15 > 74, '52+5 < 20+3*15 and 20+4*15 > 74')


if __name__ == '__main__':
    star_gains()
    check([weighted_traces(k) for k in (4,5)] == [34,31], '[weighted_traces(k) for k in (4,5)] == [34,31]')
    partitions()
    print('Triple-host minimum 75, two-host trace optima 34 and 31, and all 207 three-block faces verified.')
