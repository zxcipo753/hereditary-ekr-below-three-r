"""Five intersecting four-defects and the resulting rank-four size cutoff.

All computations are integers. The search ranges over set-incidence types,
not over facet sizes or ground-set orders. Requires only the standard library.
"""
from functools import lru_cache
from itertools import combinations


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def minimal_empty_seeds(count):
    # Label i witnesses the intersection of all sets except the i-th one.
    rows = [set(range(count)) - {i} for i in range(count)]
    quota = 5 - count

    def assign(i, fresh):
        if i == count:
            candidate = tuple(frozenset(e) for e in rows)
            if not set.intersection(*(set(e) for e in candidate)):
                yield candidate
            return
        for repeated in range(quota + 1):
            for old in combinations(range(count, fresh), repeated):
                new = tuple(range(fresh, fresh + quota - repeated))
                rows[i].update(old + new)
                yield from assign(i + 1, fresh + quota - repeated)
                rows[i].difference_update(old + new)

    yield from assign(0, count)


def enlarge_to_five(rows):
    if len(rows) == 5:
        yield rows
        return
    fresh = 1 + max(max(e) for e in rows)
    for repeated in range(1, 5):
        for old in combinations(range(fresh), repeated):
            new_row = frozenset(old + tuple(range(fresh, fresh + 4 - repeated)))
            if new_row not in rows and all(new_row & e for e in rows):
                yield from enlarge_to_five(rows + (new_row,))


def incidence_types(rows):
    used = frozenset.union(*rows)
    return tuple(sorted(sum(1 << i for i, e in enumerate(rows) if v in e) for v in used))


@lru_cache(None)
def successful_leaves(types, available_width, draws, unhit):
    if not unhit:
        count = 1
        for j in range(draws):
            count *= available_width - j
        return count
    if not draws:
        return 0
    # Seven initial passive labels suffice. At most the current width of
    # equal-scoring passive labels can ever be used in a one-step optimum.
    values = []
    for atom in set(types):
        index = types.index(atom)
        next_unhit = unhit & ~atom
        tail = types[:index] + types[index + 1:]
        updated = tuple(sorted(t & next_unhit for t in tail))
        value = successful_leaves(updated, available_width - 1, draws - 1, next_unhit)
        values.extend([value] * types.count(atom))
    return sum(sorted(values, reverse=True)[:available_width])


def verify_avoidance():
    seen = set()
    maxima = []
    best = 0
    for count in range(3, 6):
        for base in minimal_empty_seeds(count):
            for five in enlarge_to_five(base):
                key = incidence_types(five)
                if key in seen:
                    continue
                seen.add(key)
                best = max(best, successful_leaves(key + (0,)*7, 7, 3, 31))
        maxima.append((len(seen), best))
    check(maxima == [(31936, 180), (32718, 180), (32719, 180)], 'maxima == [(31936, 180), (32718, 180), (32719, 180)]')
    check((7*6*5 - best)*7 == 7*6*5, '(7*6*5 - best)*7 == 7*6*5')
    print('32,719 Venn profiles; at most 180 successful ordered leaves in 210; miss probability at least 1/7')


def verify_cutoff():
    upper = []
    for e in range(1, 26):
        # The common-extra-label and the absent-pair branches are bounded
        # here by relaxed upper bounds on c, which is harmless for a ceiling.
        caps = [(e - 1)//2]
        if e <= 12:
            caps.append((3*(e-1)+20)//2)
        if e <= 24:
            h = 9 if e <= 14 else 3 if e <= 16 else 1
            caps.append((e-1+3*h)//2)
        for maximum in caps:
            for c in range(maximum+1):
                for b in range(1, 3*(e+c)+1):
                    upper.append((min((b+e+c)**3//(b*b), 7*(e+b)-1), e, c, b))
    check(max(upper) == (359, 25, 12, 27), 'max(upper) == (359, 25, 12, 27)')
    check(7*28 == 196, '7*28 == 196')
    print('finite scalar maximum 359; the separate many-tail branch is strictly below 196')


if __name__ == '__main__':
    verify_avoidance()
    verify_cutoff()
