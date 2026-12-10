"""Exact checks for weighted flow, slice compression and projective traces.

This script uses only the Python standard library. The rank-150 host is
counted by orbit types, without constructing its rank graph.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
from functools import lru_cache


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def popcount(mask):
    return bin(mask).count("1")


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def simplex_examples():
    """Check all symmetric decreasing weight rays of the eight-point example."""
    cohort, others, rank, threshold = 5, 3, 4, 3
    counts = []
    for cutoffs in combinations_with_replacement(range(-1, others + 1), cohort + 1):
        chosen = core_star = outer_star = 0
        for a, cutoff in enumerate(reversed(cutoffs)):
            for b in range(cutoff + 1):
                count = comb(cohort, a) * comb(others, b)
                chosen += count * (a >= threshold and a + b >= rank)
                core_star += count * a // cohort
                outer_star += count * b // others
        check(64 * chosen <= 59 * core_star, '64 * chosen <= 59 * core_star')
        counts.append((chosen, core_star, outer_star))
    check(counts[-1] == (118, 128, 128), 'counts[-1] == (118, 128, 128)')
    check(len(counts) == 210, 'len(counts) == 210')
    members = [set(x) for x in combinations(range(8), 4) if len(set(x) & set(range(5))) >= 3]
    check(len(members) == comb(7, 3) == 35, 'len(members) == comb(7, 3) == 35')
    check(all(a & b for a, b in combinations(members, 2)), 'all(a & b for a, b in combinations(members, 2))')
    tau = next(j for j in range(1, 5)
               if any(all(set(c) & a for a in members) for c in combinations(range(8), j)))
    check(tau == 3, 'tau == 3')
    print("8-simplex majority: size = largest star = 35, tau = 3;"
          " optimal weighted ratio 59/64 on all 210 invariant ideals")


def cube_and_slice():
    """Test the entire compressed matrix at rank two, and biased identities."""
    n = 4
    whole = (1 << n) - 1
    middle = [a for a in range(1 << n) if popcount(a) == 2]
    # All intersecting subfamilies of the middle layer.
    count = 0
    for mask in range(1 << len(middle)):
        fam = [a for i, a in enumerate(middle) if mask >> i & 1]
        if any(not (a & b) for a, b in combinations(fam, 2)):
            continue
        up = [int(any((a & v) == a for a in fam)) for v in range(1 << n)]
        sign = [up[v] - up[whole ^ v] for v in range(1 << n)]
        spectrum = [sum(h * (-1) ** popcount(s & x) for x, h in enumerate(sign))
                    for s in range(1 << n)]
        check(all(spectrum[a ^ b] == 0 for a in middle for b in middle), 'all(spectrum[a ^ b] == 0 for a in middle for b in middle)')
        count += 1
    check(count == 27, 'count == 27')
    for n in range(4, 50):
        for r in range(2, n // 2 + 1):
            p = Fraction(r, n)
            if p >= Fraction(1, 3):
                # Euclidean form of a one-bit p-biased Walsh conjugation.
                check((1 - 2*p) ** 2 * comb(n, r) < 2 * comb(n - 1, r - 1), '(1 - 2*p) ** 2 * comb(n, r) < 2 * comb(n - 1, r - 1)')
            covariance = Fraction(choose(n - 2, r - 2), comb(n, r)) - p**2
            check(covariance == -p * (1-p) / (n-1), 'covariance == -p * (1-p) / (n-1)')
    for den in range(3, 18):
        for num in range(1, (den+1)//2):
            p = Fraction(num, den)
            atoms = [(a, p**popcount(a) * (1-p)**(3-popcount(a))) for a in range(8)]
            q = sum(w for a, w in atoms if popcount(a) >= 2)
            covariance = q - q * sum(w for a, w in atoms if a != 0)
            lhs = (1-p)**2 * q * (1-q)
            check(covariance == (1-p)**3 * q and lhs > covariance, 'covariance == (1-p)**3 * q and lhs > covariance')
            check(lhs-covariance == (1-p)**2 * q * (p-q), 'lhs-covariance == (1-p)**2 * q * (p-q)')
    print("Walsh slice zero on all 27 intersecting subfamilies at (n,r)=(4,2);"
          " biased and slice covariance formulas verified")


@lru_cache(maxsize=None)
def tag_count(n, width, k):
    """Count subsets lying in at least one width-interval on an n-cycle."""
    if k == 0:
        return 1
    if not 1 <= k <= width:
        return 0
    gap = n - width
    # Mark a selected site and use inclusion-exclusion on empty gaps.
    terms = sum((-1)**(j-1) * comb(k, j) * choose(n-1-j*gap, k-1)
                for j in range(1, min(k, (n-k)//gap) + 1))
    total, rem = divmod(n * terms, k)
    check(rem == 0, 'rem == 0')
    return total


def witness_profiles():
    """Compare true rank, prefix and facet-count-weight measures for two upsets."""
    old, b, helpers, n, width, r = 13, 5, 2, 337, 294, 150
    threshold = 7
    for small_n in range(3, 10):
        for m in range(1, small_n):
            windows = [{(t + x) % small_n for t in range(m)} for x in range(small_n)]
            for k in range(small_n + 1):
                direct = sum(any(set(a) <= window for window in windows)
                             for a in combinations(range(small_n), k))
                check(tag_count(small_n, m, k) == direct, 'tag_count(small_n, m, k) == direct')
    # For each j, N, individual old/helper/tag stars and all-old strict majority.
    profile = []
    for j in range(old + width + 1):
        total = os = hs = ts = maj = 0
        for u in range(old + 1):
            for a in range(2 if u <= b else 1):
                k = j - u - a
                multiplicity = comb(old, u) * helpers**a * tag_count(n, width, k)
                total += multiplicity
                os += u * multiplicity
                hs += a * multiplicity
                ts += k * multiplicity
                maj += (u >= threshold) * multiplicity
        check(os % old == hs % helpers == ts % n == 0, 'os % old == hs % helpers == ts % n == 0')
        stars = (os // old, hs // helpers, ts // n)
        check(stars[0]*old + stars[1]*helpers + stars[2]*n == j*total, 'stars[0]*old + stars[1]*helpers + stars[2]*n == j*total')
        profile.append((total, *stars, maj))
    _, delta, hs, ts, majority_rank = profile[r]
    check(delta == max(delta, hs, ts), 'delta == max(delta, hs, ts)')
    check(majority_rank < delta, 'majority_rank < delta')
    minfacet = width + b + 1
    check(minfacet == 2*r, 'minfacet == 2*r')
    ratios = {}
    the_stars = [0, 0, 0]
    maj_mass = star_mass = 0
    best_prefix = [(Fraction(0), 0), (Fraction(0), 0)]
    for j, (_, os, hs, ts, maj) in enumerate(profile):
        the_stars = [c+s for c, s in zip(the_stars, (os, hs, ts))]
        if j >= r:
            maj_mass += maj
            star_mass += os
            maxstar = max(the_stars)
            check(the_stars[0] == maxstar, 'the_stars[0] == maxstar')
            ratios[j] = (Fraction(maj_mass, maxstar), Fraction(star_mass, maxstar))
            for i, value in enumerate(ratios[j]):
                best_prefix[i] = max(best_prefix[i], (value, j))
    # w(A) = number of all k-faces containing A, evaluated by reversing the sum.
    cutoff = minfacet
    weights = [0, 0]
    for u, a in product(range(old + 1), range(2)):
        if a and u > b:
            continue
        k = cutoff - a - u
        total = comb(old, u) * helpers**a * tag_count(n, width, k)
        for nu in range(threshold, u + 1):
            weights[0] += total * comb(u, nu) * sum(
                choose(cutoff-u, k0) for k0 in range(max(0, r-nu), cutoff-u + 1))
        # Fraction of cutoff-faces of the given type containing a specified old point.
        weights[1] += total * u // old * sum(
            comb(cutoff-1, k0) for k0 in range(r-1, cutoff))
    maxweight = 2**(cutoff-1) * max(profile[cutoff][1:4])
    adaptive = tuple(Fraction(x, maxweight) for x in weights)
    full = ratios[len(profile)-1]
    def ppm(x):
        return x.numerator * 10**6 // x.denominator
    print("rank-150 witness: floor(1e6 * winning mass / largest star),"
          " columns = old-majority / old-star")
    print("  actual rank:", ppm(Fraction(majority_rank, delta)), 10**6)
    print("  p=1/2, full host:", *(ppm(x) for x in full))
    print("  best flat prefix:", *((ppm(x), j) for x, j in best_prefix))
    print("  number-of-300-face extensions weight:", *(ppm(x) for x in adaptive))
    check(all(0 < x < 1 for x in (*full, *adaptive)), 'all(0 < x < 1 for x in (*full, *adaptive))')
    check(all(j == 307 and 0 < x < 1 for x, j in best_prefix), 'all(j == 307 and 0 < x < 1 for x, j in best_prefix)')
    check(tuple(ppm(x) for x in full) == (544380, 700288), 'tuple(ppm(x) for x in full) == (544380, 700288)')
    check(tuple(ppm(x) for x in adaptive) == (567083, 546027), 'tuple(ppm(x) for x in adaptive) == (567083, 546027)')
    return profile


def private_facets():
    n, width = 337, 294
    tag = set(range(0, 294, 3)) | {293}
    tag.update(sorted(set(range(width)) - tag)[:144-len(tag)])
    check(len(tag) == 144, 'len(tag) == 144')
    arcs = [{(start + x) % n for x in range(width)} for start in range(n)]
    check([start for start, arc in enumerate(arcs) if tag <= arc] == [0], '[start for start, arc in enumerate(arcs) if tag <= arc] == [0]')
    support0 = set(range(5)) | {13} | {15+x for x in arcs[0]}
    support1 = {0,1,2,3,5,13} | {15+x for x in arcs[0]}
    check(len(support0) == len(support1) == 300, 'len(support0) == len(support1) == 300')
    check(len(support0 & support1) == 299 and 0 in support0 & support1, 'len(support0 & support1) == 299 and 0 in support0 & support1')
    check(len(set(range(5)) | {13} | {15+x for x in tag}) == 150, 'len(set(range(5)) | {13} | {15+x for x in tag}) == 150')
    check(2*n//(n-width+1) == 15, '2*n//(n-width+1) == 15')
    print("two private 150-faces, two forced 300-facets, intersection 299;"
          " minimal nonface size <=15")


def exterior_check():
    """Verify one noncommuting packing in the real exterior tensor model."""
    basis = list(combinations(range(4), 2))
    def wedge(a, b):
        return [a**i*b**j - a**j*b**i for i, j in basis]
    def hodge(v):
        result = []
        for i, j in basis:
            k, l = sorted(set(range(4)) - {i,j})
            perm = [k,l,i,j]
            parity = sum(perm[a] > perm[b] for a,b in combinations(range(4), 2))
            result.append((-1)**parity * v[basis.index((k,l))])
        return result
    packed = [(1,2,(1,0)), (2,3,(1,1)), (3,4,(0,1))]
    for a,b,u in packed:
        for x,y,v in packed:
            inner = sum(m*n for m,n in zip(wedge(a,b),hodge(wedge(x,y))))
            check(inner * sum(m*n for m,n in zip(u,v)) == 0, 'inner * sum(m*n for m,n in zip(u,v)) == 0')
    # The first two projections do not commute: rectangular line Gram is nonzero
    # and the two vectors are independent. Disjoint first/third edges are orthogonal.
    check(packed[0][2] != packed[1][2] and sum(
        a*b for a,b in zip(packed[0][2],packed[1][2])) != 0, 'packed[0][2] != packed[1][2] and sum( a*b for a,b in zip(packed[0][2],packed[1][2])) != 0')
    # Coefficient on each 2r-set in a simplex of order m.
    for r in range(1, 7):
        for m in range(2*r, 2*r+15):
            coefficient = Fraction(1, comb(m-r, r))
            check(coefficient * comb(m-1, 2*r-1) * comb(2*r-1,r-1) == comb(m-1,r-1), 'coefficient * comb(m-1, 2*r-1) * comb(2*r-1,r-1) == comb(m-1,r-1)')
    print("noncommuting exterior tensor example and exact simplex cover loads passed")


def projective_shadows_and_shifts():
    # Four rational lines in R^2. Codes 0 and 15 stand for zero and the plane.
    codes = [0, 1, 2, 4, 8, 15]
    dual = {0:15, 1:2, 2:1, 4:8, 8:4, 15:0}
    def dim(code):
        return 0 if not code else (1 if code in (1,2,4,8) else 2)
    def span(a, b):
        return a or b if not a or not b or a == b else 15
    def meet(a, b):
        if a == b or b == 15:
            return a
        return b if a == 15 else 0
    def orth(a, b):
        return meet(dual[a], b) == b
    pairs = [(a,b) for a,b in product(codes, repeat=2) if orth(a,b)]
    check(len(pairs) == 15, 'len(pairs) == 15')
    for k in (1,2,3):
        for sequence in product(pairs, repeat=k):
            vec = [a for a,_ in sequence] + [b for _,b in sequence]
            spans = vec[:]
            values = [sum(map(dim, spans))]
            for q in range(1, k+1):
                spans = [span(x,vec[(i+q)%(2*k)]) for i,x in enumerate(spans)]
                values.append(sum(map(dim, spans)))
            check(values[-1] >= 2*values[0], 'values[-1] >= 2*values[0]')
            check(all(k*x >= (k+q)*values[0] for q,x in enumerate(values)), 'all(k*x >= (k+q)*values[0] for q,x in enumerate(values))')
            check(all(2*values[q] >= values[q-1]+values[q+1] for q in range(1,k)), 'all(2*values[q] >= values[q-1]+values[q+1] for q in range(1,k))')
    edges = list(combinations(range(4), 2))
    rest = [tuple(sorted(set(range(4)) - set(e))) for e in edges[:3]]
    for assignment in product(pairs, repeat=3):
        initial = dict(zip(edges[:3], [a for a,_ in assignment]))
        initial.update(zip(rest, [b for _,b in assignment]))
        shifted = initial.copy()
        for i in (2,3):
            left, right = initial[(0,i)], initial[(1,i)]
            shifted[(0,i)], shifted[(1,i)] = span(left,right), meet(left,right)
        check(sum(map(dim,initial.values())) == sum(map(dim,shifted.values())), 'sum(map(dim,initial.values())) == sum(map(dim,shifted.values()))')
        check(all(orth(shifted[e],shifted[f]) for e,f in zip(edges[:3],rest)), 'all(orth(shifted[e],shifted[f]) for e,f in zip(edges[:3],rest))')
    print("cyclic projective shadows: all 15, 225, 3375 line/plane configurations;"
          " all 3375 vector shifts on the four-point rank-two simplex passed")


def fixed_rank_ranges():
    # A scalar packing on nine points separates the fixed and mixed ranges.
    old = frozenset(range(1, 5))
    ground = frozenset(range(9))
    pairs = [frozenset((0, i)) for i in old]
    family = pairs + [old]
    check(all(a & b for a, b in combinations(family, 2)), "Disjoint nonzero scalar spaces")
    four_slices = [frozenset({0}) | (old - {i}) for i in old]
    check(all(sum(edge <= s for edge in pairs) == 3 for s in four_slices),
          "The four fixed-rank inequalities must each force full slice mass")
    check(frozenset.intersection(*four_slices) == {0} and old <= ground - {0},
          "The forced centre misses the rank-four slice")
    check(all(len(s) < 4+2 for s in four_slices), "Mixed-rank threshold at rank two")


if __name__ == '__main__':
    fixed_rank_ranges()
    simplex_examples()
    cube_and_slice()
    witness_profiles()
    private_facets()
    exterior_check()
    projective_shadows_and_shifts()
