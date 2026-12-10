"""Balanced cross-intersecting triple transversals (standard-library exact census).

Default proves the sharp universal bound ten. --matching-two sharpens ten
to nine when there are two disjoint members. --quick proves the weaker
bound fourteen used at rank four, with an even smaller enumeration.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def size(mask):
    return bin(mask).count("1")


def triples(n):
    return [sum(1 << v for v in t) for t in combinations(range(n), 3)]


@lru_cache(maxsize=None)
def options(n):
    # A branch of matching number one/two always hits one of its fixed edges.
    # The at most two fresh labels used by a new triple can be renamed in order.
    return tuple(v for v in triples(n+2) if (v >> n) in (0,1,3))


def balanced_rectangle(family, k):
    """Is there a k by k cross-intersecting rectangle? The two sides may overlap."""
    family = list(family)
    while len(family) >= k:
        keep = [v for v in family if sum(bool(v & w) for w in family) >= k]
        if len(keep) == len(family):
            break
        family = keep
    if len(family) < k:
        return False
    neighbors = [sum(1 << j for j,w in enumerate(family) if v & w) for v in family]

    def search(available, needed, right):
        # Sources retaining the entire residual right pool can all be used freely.
        lossless = [j for j in available if (right & neighbors[j]) == right]
        needed -= len(lossless)
        if needed <= 0:
            return True
        spent = set(lossless)
        keep = [j for j in available if j not in spent and size(right & neighbors[j]) >= k]
        for i in range(len(keep)-needed+1):
            j = keep[i]
            if search(keep[i+1:], needed-1, right & neighbors[j]):
                return True
        return False

    return search(list(range(len(family))), k, (1 << len(family))-1)


def small_matching(left, right, target):
    assigned = {}

    def augment(v, seen):
        for w in right:
            if v & w or w in seen:
                continue
            seen.add(w)
            if w not in assigned or augment(assigned[w],seen):
                assigned[w] = v
                return True
        return False

    if target <= 0:
        return
    for v in left:
        if augment(v,set()) and len(assigned) >= target:
            return
    raise RuntimeError(("insufficient disjoint matching", len(left), len(right), target))


LARGE_BOARDS = set()
LARGE_CASES = 0
LARGE_MAX = 0


def check_joint(family):
    # Each matched disjoint pair can contribute to at most one side.
    h = len(family)
    small_matching(family, family, 2*h-21)
    if h < 17:
        return
    family = tuple(sorted(family))
    if family in LARGE_BOARDS:
        return
    LARGE_BOARDS.add(family)
    global LARGE_CASES, LARGE_MAX
    n = max(family).bit_length()
    def misses(v):
        return sum(1<<j for j,e in enumerate(family) if not v & e)
    pair_masks = [misses((1<<i)|(1<<j)) for i,j in combinations(range(n),2)]
    triple_masks = [misses(v) for v in triples(n)]
    for missing in range(h-17+1):
        for ids in combinations(range(h),missing):
            omitted = sum(1<<j for j in ids)
            if any((v & ~omitted) == 0 for v in pair_masks):
                continue
            # Every three-transversal of a family of covering number three
            # uses only labels already in the family.
            total_covers = sum((v & ~omitted) == 0 for v in triple_masks)
            bound = h-missing+2*total_covers
            check(bound <= 29, 'bound <= 29')
            LARGE_MAX = max(LARGE_MAX, bound)
            LARGE_CASES += 1


def product_hosting():
    words = [(1<<a)|(1<<(3+b))|(1<<(6+c)) for a,b,c in product(range(3),repeat=3)]
    forbidden = [sum(1<<i for i in ids) for ids in combinations(range(27),3)
                 if all(not (words[i] & words[j]) for i,j in combinations(ids,2))]
    check(len(forbidden) == 36, 'len(forbidden) == 36')
    pair_covers = [sum(1<<l for l,a in enumerate(words) if a & ((1<<i)|(1<<j)))
                   for i,j in combinations(range(9),2)]
    seen = set()
    def visit(candidates, present):
        if candidates in seen:
            return
        seen.add(candidates)
        if any((candidates & ~p) == 0 for p in pair_covers):
            return
        check(present, 'present')
        if size(candidates) == 17:
            return
        e = present[0]
        while e:
            bit = e & -e
            e ^= bit
            visit(candidates ^ bit, [t for t in present if not t & bit])
    visit((1<<27)-1, forbidden)
    check(len(seen) == 20195, 'len(seen) == 20195')
    # Left triples use exactly one of each column; right triples one of each row.
    left = [sum(1<<(3*i+j) for j,i in enumerate(t)) for t in product(range(3),repeat=3)
            if len(set(t)) > 1]
    right = [sum(1<<(3*i+j) for i,j in enumerate(t)) for t in product(range(3),repeat=3)
             if len(set(t)) > 1]
    check(len(left) == len(right) == 24, 'len(left) == len(right) == 24')
    small_matching(left, right, 24)
    print("Nine-cell product: 20195 deletion nodes; matching pairing the 24 nonconstant triples verified.")


def intersecting_source(k, joint):
    nodes = 0
    terminals = Counter()

    def visit(edges, n):
        nonlocal nodes
        nodes += 1
        witness = 0
        for s in (1,2):
            for ij in combinations(range(n), s):
                pair = sum(1 << i for i in ij)
                if all(pair & e for e in edges):
                    witness = pair
                    break
            if witness:
                break
        if not witness:
            family = [v for v in options(n) if v.bit_length() <= n and all(v & e for e in edges)]
            terminals[len(family)] += 1
            check(len(family) <= 14 and not balanced_rectangle(family, k), 'len(family) <= 14 and not balanced_rectangle(family, k)')
            if joint:
                check_joint(family)
            return
        for v in options(n):
            if not v & witness and all(v & e for e in edges):
                visit(edges + (v,), max(n, v.bit_length()))

    visit((7,),3)
    check(nodes == 5101 and terminals == {10:369,11:314,12:722,13:1283,14:33}, 'nodes == 5101 and terminals == {10:369,11:314,12:722,13:1283,14:33}')
    print("Matching number one:", nodes, "nodes, terminal blocker sizes", dict(sorted(terminals.items())))


CELLS = tuple((1 << x) | (1 << y) for x in range(3) for y in range(3,6))
INTERNAL = tuple(v for v in triples(6) if v & 7 and v & 56)
CELL_IN = {v:sum(1 << j for j,p in enumerate(CELLS) if (v & p) == p) for v in INTERNAL}


@lru_cache(maxsize=12000)
def edge_representatives(n, cell, blocks):
    # A permutation within a group of twin labels fixes each previously chosen edge.
    # A branch needs to use only a prefix of the available labels of such a group.
    free_groups = tuple(g & ~cell for g in blocks if size(g & ~cell) > 1)
    answer = []
    for v in options(n):
        if v & cell or not v & 63:
            continue
        canonical = True
        for group in free_groups:
            selected, other = v & group, group & ~v
            if selected and other and selected >= (other & -other):
                canonical = False
                break
        if canonical:
            answer.append(v)
    return tuple(answer)


def matching_two(k, joint):
    nodes = 0
    terminals = Counter()

    def visit(edges, pair_unions, blocks, n, unresolved, ext, internal):
        nonlocal nodes
        nodes += 1
        fixed = [v for v in internal if not CELL_IN[v] & unresolved]
        outside_count = sum(size(s) for s in ext if s >= 0)
        # Charge to an unresolved cell if possible. Its FINAL pair degree is <=3.
        if len(fixed) + outside_count + 3*size(unresolved) < k:
            return
        if not unresolved:
            family = fixed[:]
            for cell, s in zip(CELLS, ext):
                while s:
                    bit = s & -s
                    family.append(cell | bit)
                    s ^= bit
            terminals[len(family)] += 1
            check(not balanced_rectangle(family,k), 'not balanced_rectangle(family,k)')
            if joint:
                check_joint(family)
            return

        j = (unresolved & -unresolved).bit_length()-1
        for v in edge_representatives(n, CELLS[j], blocks):
            # A third disjoint edge places the system in the product case.
            if any(not (u & v) for u in pair_unions):
                continue
            nxt = list(ext)
            new_unresolved = unresolved
            for i, cell in enumerate(CELLS):
                if not v & cell:
                    nxt[i] &= v & ~63
                    new_unresolved &= ~(1 << i)
            new_blocks = [part for g in blocks for part in (g & v,g & ~v) if part]
            fresh = v & ~((1 << n)-1)
            if fresh:
                new_blocks.append(fresh)
            new_pairs = tuple(u | v for u in edges if not u & v)
            visit(edges+(v,), pair_unions+new_pairs, tuple(sorted(new_blocks)),
                  max(n,v.bit_length()), new_unresolved, tuple(nxt),
                  tuple(t for t in internal if t & v))

    visit((7,56), (63,), (7,56), 6, (1 << 9)-1, (-1,)*9, INTERNAL)
    expected = {15:10619, 11:578070, 10:1203836}
    # Nodes discarded on creation of a three-matching do not reach visit().
    check(0 < nodes <= expected[k], '0 < nodes <= expected[k]')
    known = {15:1381,16:239,17:132,18:30,19:12,21:6}
    if k <= 11:
        known.update({11:96830,12:38471,13:14439,14:4047})
    if k == 10:
        known[10] = 213933
    check(terminals == known, 'terminals == known')
    print("Matching number two:", nodes, "nodes, terminal blocker sizes", dict(sorted(terminals.items())))


def product_and_witness():
    # Numerators of the tensor eigenvalues before dividing by the constant degree 8.
    eigenvalues = [a*b*c for a in (2,-1,-1) for b in (2,-1,-1) for c in (2,-1,-1)]
    check(eigenvalues.count(8) == 1 and max(abs(v) for v in eigenvalues if v != 8) == 4, 'eigenvalues.count(8) == 1 and max(abs(v) for v in eigenvalues if v != 8) == 4')
    f = triples(5)
    check(len(f) == 10 and all(a & b for a in f for b in f), 'len(f) == 10 and all(a & b for a in f for b in f)')
    check(all(any(not (p & e) for e in f) for p in (sum(1<<i for i in c) for c in combinations(range(5),2))), 'all(any(not (p & e) for e in f) for p in (sum(1<<i for i in c) for c in combinations(range(5),2)))')
    # A matching-two extremizer at nine.
    seed = (7,56,22,14,21,13,19,11)
    check(not any(all(not (x & y) for x,y in combinations(t,2)) for t in combinations(seed,3)), 'not any(all(not (x & y) for x,y in combinations(t,2)) for t in combinations(seed,3))')
    check(not 7 & 56, 'not 7 & 56')
    h = [v for v in triples(6) if all(v & w for w in seed)]
    check(balanced_rectangle(h,9), 'balanced_rectangle(h,9)')
    check(all(any(not (p & e) for e in seed)
               for p in (sum(1 << i for i in c) for c in combinations(range(6),2))), 'all(any(not (p & e) for e in seed) for p in (sum(1 << i for i in c) for c in combinations(range(6),2)))')
    print("Three disjoint source triples: norm 1/2 off constants; extremizers at ten and nine verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--quick',action='store_true')
    modes.add_argument('--matching-two',action='store_true')
    args = parser.parse_args()
    product_and_witness()
    intersecting_source(15 if args.quick else 11, not args.quick)
    matching_two(15 if args.quick else 10 if args.matching_two else 11, not args.quick)
    if not args.quick:
        check((len(LARGE_BOARDS), LARGE_CASES, LARGE_MAX) == (162,47574,29), '(len(LARGE_BOARDS), LARGE_CASES, LARGE_MAX) == (162,47574,29)')
        print("At 162 distinct large boards, all 47574 large covering-three subfamilies passed; bound 29 attained.")
        product_hosting()


if __name__ == '__main__':
    main()
