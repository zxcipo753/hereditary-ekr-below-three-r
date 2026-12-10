"""Finite checks in the rank-four absorption lemmas. Standard Python only."""
from itertools import combinations, product


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def subsets(items, k):
    return [frozenset(a) for a in combinations(items, k)]


def seven_labels():
    vertices = range(7)
    triples = subsets(vertices, 3)
    fours = subsets(vertices, 4)
    targets = {q: frozenset(i for i, a in enumerate(fours) if q <= a)
               for q in triples}
    check(all(len(t) == 4 for t in targets.values()), 'all(len(t) == 4 for t in targets.values())')
    check(min(sum(q <= a for a in fours) for q in subsets(vertices, 2)) == 10, 'min(sum(q <= a for a in fours) for q in subsets(vertices, 2)) == 10')
    for q, r in combinations(triples, 2):
        both = targets[q] | targets[r]
        check(len(both) == (7 if len(q & r) == 2 else 8), 'len(both) == (7 if len(q & r) == 2 else 8)')
        if len(both) == 7:
            check(all(q & r <= fours[j] for j in both), 'all(q & r <= fours[j] for j in both)')
    for q, r, s in combinations(triples, 3):
        check(len(targets[q] | targets[r] | targets[s]) >= 9, 'len(targets[q] | targets[r] | targets[s]) >= 9')


def matching_model():
    patterns = [frozenset(2*j+a for j, a in enumerate(s))
                for s in product((0, 1), repeat=4)]
    ground = frozenset(range(8))
    pairs = [(a, ground-a) for a in patterns if 0 in a]
    check(len(pairs) == 8 and {a for p in pairs for a in p} == set(patterns), 'len(pairs) == 8 and {a for p in pairs for a in p} == set(patterns)')
    for family in product(*pairs):
        check(len(set(family)) == 8 and all(a & b for a, b in combinations(family, 2)), 'len(set(family)) == 8 and all(a & b for a, b in combinations(family, 2))')


def independent_set_lemma():
    count = 0
    for n in range(2, 7):
        ground = (1 << n) - 1
        edges = [(1 << i) | (1 << j) for i, j in combinations(range(n), 2)]
        by_size = sorted(range(1 << n), key=lambda a: -bin(a).count('1'))
        for mask in range(1 << len(edges)):
            edge_list = [e for i, e in enumerate(edges) if mask & (1 << i)]
            used = 0
            for e in edge_list:
                used |= e
            if used != ground:
                continue
            independent = [a for a in by_size if all(a & e != e for e in edge_list)]
            alpha = bin(independent[0]).count('1')
            covered = 0
            for a in independent:
                if bin(a).count('1') < alpha:
                    break
                covered |= a
            if covered != ground:
                continue
            count += 1
            for a in independent:
                neighbors = 0
                for e in edge_list:
                    if a & e:
                        neighbors |= e
                check(bin(a).count('1') <= bin(neighbors & ~a).count('1'), "bin(a).count('1') <= bin(neighbors & ~a).count('1')")
            check(2 * alpha <= n, '2 * alpha <= n')
    return count


if __name__ == '__main__':
    seven_labels()
    matching_model()
    graphs = independent_set_lemma()
    print('Seven-label trace targets, eight complementary matching pairs, and',
          graphs, 'graphs satisfying the maximum-independent-set hypotheses verified.')
