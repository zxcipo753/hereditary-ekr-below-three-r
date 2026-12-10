"""Exact finite checks for the rank-four, minimum-nine residual theorem."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def size(mask):
    return bin(mask).count('1')


TRIPLES = [t for t in range(128) if size(t) == 3]
PAIRS = [t for t in range(128) if size(t) == 2]
MODELS = [(7, 11, 21, 25, 44, 50), (7, 25, 42, 52)]


def count_unspanned():
    forbidden = [sum(1 << j for j, u in enumerate(TRIPLES) if u & t == 0) for t in TRIPLES]
    memberships = [sum(1 << j for j, p in enumerate(PAIRS) if p & t == p) for t in TRIPLES]
    covers = [sum(1 << j for j, p in enumerate(PAIRS) if p & t) for t in TRIPLES]

    def enum(available, reversible, present, used):
        if not reversible:
            return 0
        if not available:
            return int(used and not (reversible & present))
        bit = available & -available
        i = bit.bit_length() - 1
        rest = available ^ bit
        return enum(rest, reversible, present, used) + enum(rest & ~forbidden[i],
                    reversible & covers[i], present | memberships[i], True)

    return enum((1 << 35) - 1, (1 << 21) - 1, 0, False)


def orbit(K):
    labels = {t: [i for i in range(7) if t & (1 << i)] for t in K}
    return {tuple(sorted(sum(1 << perm[i] for i in labels[t]) for t in K))
            for perm in permutations(range(7))}


def main():
    seen = set()
    for K, expected in zip(MODELS, [[33], [12, 18, 33]]):
        check(all(t & u for t in K for u in K), 'all(t & u for t in K for u in K)')
        covers = [p for p in PAIRS if all(p & t for t in K)]
        check(covers == expected and all(p & t != p for p in covers for t in K), 'covers == expected and all(p & t != p for p in covers for t in K)')
        copies = orbit(K)
        check(not seen & copies, 'not seen & copies')
        seen.update(copies)
    check(count_unspanned() == len(seen), 'count_unspanned() == len(seen)')
    print('All', len(seen), 'labelled nonempty intersecting systems with a pair cover and no spanned pair cover split into the two stated classes.')
    K = set(MODELS[1]); pairs = [12, 18, 33]
    one_each = {t for t in range(64) if all(size(t & p) == 1 for p in pairs)}
    check(one_each == K | {63 ^ t for t in K}, 'one_each == K | {63 ^ t for t in K}')
    conflicts = {tuple(sorted((t, t ^ 63))) for t in range(64) if size(t) == 3 and t not in one_each}
    by_pair = {}
    for t, u in conflicts:
        doubled = tuple(i for i, p in enumerate(pairs) if size(t & p) != 1)
        check(len(doubled) == 2 and all(size(t & pairs[i]) + size(u & pairs[i]) == 2 for i in doubled), 'len(doubled) == 2 and all(size(t & pairs[i]) + size(u & pairs[i]) == 2 for i in doubled)')
        by_pair[doubled] = by_pair.get(doubled, 0) + 1
    check(set(by_pair.values()) == {2} and len(by_pair) == 3, 'set(by_pair.values()) == {2} and len(by_pair) == 3')
    check(2*comb(8, 3)-comb(7, 3) == 77, '2*comb(8, 3)-comb(7, 3) == 77')
    check(Q(11 * 77, 56) > 15, 'Q(11 * 77, 56) > 15')
    check(Q(3, 7)**2 <= Q(4, 7)**3, 'Q(3, 7)**2 <= Q(4, 7)**3')
    check((Q(64, 5)*(27-6)).numerator // (Q(64, 5)*(27-6)).denominator == 268, '(Q(64, 5)*(27-6)).numerator // (Q(64, 5)*(27-6)).denominator == 268')
    check({63 ^ p for p in pairs} == {s for s in range(64) if size(s) == 4 and not any(s & k == k for k in K)}, '{63 ^ p for p in pairs} == {s for s in range(64) if size(s) == 4 and not any(s & k == k for k in K)}')
    check(45*111 < 56*(111-19), "Six-point residual bound at nine")
    check(7*30 < 3*75 and 7*(12+13) < 3*75, "Pasch row bounds at eight")
    check(3*9//2 == 13, "Sum of three pairwise row upper bounds")
    for remainder, maximum in ((24, 55), (27, 62), (26, 60)):
        possible = [(d, a) for d in range(1, 300) for a in range(d + 1, 301)
                    if 7 * a <= 4 * d + 7 * remainder]
        check(max(a for d, a in possible) <= maximum < 65, 'max(a for d, a in possible) <= maximum < 65')
    check([(n, k) for n in range(8, 12) for k in range(n+1) if 8*n+k == 78] == [(9, 6)], '[(n, k) for n in range(8, 12) for k in range(n+1) if 8*n+k == 78] == [(9, 6)]')
    check(6*comb(3, 2) + 3*comb(4, 2) == 36, '6*comb(3, 2) + 3*comb(4, 2) == 36')
    print('Pasch complementary conflicts: two per pair of rows. Numerical endpoint reductions and the near-saturation bound verified.')


if __name__ == '__main__':
    main()
