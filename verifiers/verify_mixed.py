"""Exact arithmetic for the mixed, rank-weighted hereditary EKR theorem.

The scalar certificate is included below so this file can be run alone.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def bits(mask):
    return bin(mask).count("1")


def subsets(mask):
    a = mask
    while True:
        yield a
        if not a:
            return
        a = (a-1) & mask


def row_coefficient(b, a, r, i):
    n = a - i
    return Q(b-a-1+i, n+1) + min(Q(n, b-a+1), Q(b-a-r+i, n+1))


def check_rank_comparisons():
    # The polynomial decrements in (M3) can be certified with very small
    # integers. All ranks a are tested, including a=1 in each row.
    tests = 0
    for r in range(2, 240):
        for b in {2*r, (20*r+6)//7, (20*r+6)//7-1}:
            previous_cost = Q(0)
            last = [row_coefficient(b, 1, r, i) for i in (0,1)]
            for a in range(2, r+1):
                cost = (1 + previous_cost) * Q(a-1, b-a+1)
                check(cost >= previous_cost, 'cost >= previous_cost')
                previous_cost = cost
                for i in (0, 1):
                    n, C = a-i, b+1-i
                    check(b*(C-n)*(C-n+1) >= C*n*(n+1), 'b*(C-n)*(C-n+1) >= C*n*(n+1)')
                    value = row_coefficient(b, a, r, i)
                    check(value <= last[i], 'value <= last[i]')
                    last[i] = value
                    tests += 1
            check(previous_cost == Q(sum(comb(b-1,j) for j in range(r-1)),comb(b-1,r-1)), 'previous_cost == Q(sum(comb(b-1,j) for j in range(r-1)),comb(b-1,r-1))')
    print(f"Rank comparisons: {tests} row decrements verified.")


def check_auxiliary(facets, weights, selected, deletion=None):
    ground = max(facets).bit_length()
    active = max(weights)
    masks = [v for v in range(1 << ground) if deletion is None or not v >> deletion & 1]
    domain = {v for v in masks if any(v & f == v for f in facets)}
    base = min(bits(f) for f in facets) - (deletion is not None)
    support = [i for i in range(ground) if i != deletion]
    rows = {}
    auxiliary = set()
    for a in weights:
        ambient = {v for v in domain if bits(v) == a}
        chosen = selected & ambient
        cover = {v for v in domain if bits(v) == a-1 and all(v & w for w in selected)}
        upper = {v for v in domain if bits(v) == a+1 and any(v & w == w for w in chosen)}
        wt = {v:Q(0) for v in masks}
        for face in ambient:
            for v in subsets(face):
                wt[v] += Q(1,comb(base-bits(v),a-bits(v)))
        for v in upper:
            wt[v] = Q(1)
        for v in masks:
            check(all(wt[v] <= wt[v ^ (1 << i)] for i in support if v >> i & 1), 'all(wt[v] <= wt[v ^ (1 << i)] for i in support if v >> i & 1)')
        auxiliary |= cover | chosen | upper
        rows[a] = (ambient,chosen,cover,upper,wt)
    check(all(u & v for u in auxiliary for v in auxiliary), 'all(u & v for u in auxiliary for v in auxiliary)')
    if deletion is not None:
        tails = {v ^ (1 << deletion) for v in selected if v >> deletion & 1}
        check(all(u & v for u in auxiliary for v in tails), 'all(u & v for u in auxiliary for v in tails)')
    hit = {v for v in masks if any(v & w == w for w in auxiliary)}
    factor = Q(2*len(hit),len(masks))
    check(factor <= 1, 'factor <= 1')
    total_weights = {v:sum(lam*rows[a][4][v] for a,lam in weights.items()) for v in masks}
    actual = sum(total_weights[v] for v in auxiliary)
    all_stars = [sum(x for v,x in total_weights.items() if v >> i & 1) for i in support]
    check(actual <= factor*max(all_stars), 'actual <= factor*max(all_stars)')
    lower = 0
    for a, (ambient,chosen,cover,upper,wt) in rows.items():
        lower += weights[a]*(sum(wt[v] for v in cover)+len(chosen)+len(upper))
        extra = Q(sum(comb(base-1,j) for j in range(a-1)),comb(base-1,a-1))
        for j in support:
            check(sum(w for v,w in wt.items() if v >> j & 1) == (
                (1+extra)*sum(bool(v >> j & 1) for v in ambient)
                +sum(bool(v >> j & 1) for v in upper)), 'Failed condition in check_auxiliary (sum(w for v,w in wt.items() if v >> j & 1) == ( (1+extra)*sum(bool(v >> j & 1)...)')
            for i in (0,1):
                # The noncover count with n=0 is only used for noncentred inputs.
                if a == i == 1:
                    check(not chosen, 'not chosen')
                    continue
                sel = sum((v >> j & 1) == i for v in chosen)
                lhs = sum((v >> j & 1) == i for v in upper)
                lhs += sum(wt[v] for v in cover if v >> j & 1 == i)
                check(lhs >= row_coefficient(base,a,active,i)*sel, 'lhs >= row_coefficient(base,a,active,i)*sel')
    check(lower <= actual, 'lower <= actual')
    return len(auxiliary)


def actual_hosts():
    # Two overlapping 7-facets and a third test on three 7-facets.
    tests = 0
    for facets in ([127, 254], [127, 254, 251]):
        ground = max(facets).bit_length()
        for use1,use2 in product((False,True),repeat=2):
            weights = {3:Q(5,7)}
            if use1:
                weights[1] = Q(11,4)
            if use2:
                weights[2] = Q(3,8)
            available = {v for v in range(1 << ground) if bits(v) in weights
                         and any(v & f == v for f in facets)}
            for core in (7,31):
                threshold = (bits(core)+1)//2
                chosen = {v for v in available if bits(v & core) >= threshold}
                # Saturate to make all positive-weight ambient covers selected.
                for v in sorted(available - chosen):
                    if all(v & w for w in chosen):
                        chosen.add(v)
                if any(all(v >> i & 1 for v in chosen) for i in range(ground)):
                    continue
                for deletion in [None,0,4,7]:
                    check(check_auxiliary(facets,weights,chosen,deletion) >= 1, 'check_auxiliary(facets,weights,chosen,deletion) >= 1')
                    tests += 1
    print(f"Weighted cube inequality and both extension rows checked on {tests} actual mixed hosts/deletions.")


GRID = 10**6
LARGE = 500
C = Q(20, 7)


def upper_power(x, numerator, denominator):
    """Least nonnegative grid point y for which y**denominator >= x**numerator."""
    value = x**numerator
    target = value.numerator * GRID**denominator
    scale = value.denominator
    lo, hi = -1, GRID
    while hi**denominator * scale < target:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**denominator * scale >= target:
            hi = mid
        else:
            lo = mid
    check(hi**denominator * scale >= target, 'hi**denominator * scale >= target')
    return Q(hi, GRID)


def partial_binomial(n, last):
    term = total = 1
    for j in range(1, last + 1):
        term = term * (n + 1 - j) // j
        total += term
    return total


def lower_level_cost(k, b):
    return Q(partial_binomial(b - 1, k - 2), comb(b - 1, k - 1))


def extension(k, b, i):
    n = k - i
    return Q(b - k - 1 + i, n + 1) + min(
        Q(n, b - k + 1), Q(b - 2*k + i, n + 1)
    )


def finite_bounds(k):
    m = (20*k + 6) // 7
    b = m - 1
    z = Q(m - k, b)
    pair_incidence = Q(k - 1, m - 2)
    check(pair_incidence**5 <= (1 - pair_incidence)**12, 'pair_incidence**5 <= (1 - pair_incidence)**12')
    T = lower_level_cost(k, m) / extension(k, m, 0)
    h = min(extension(k, b, i) for i in (0, 1))
    B = 1 + lower_level_cost(k, b)
    check(0 < T <= Q(637, 1308) and T**3 <= z**5, '0 < T <= Q(637, 1308) and T**3 <= z**5')

    second_moment = Q(b*(b+1), 4*(m-k)**2)
    if T <= z**2:
        moment_bound = second_moment
    else:
        moment_bound = upper_power(second_moment, 5, 6)
    eta = Q(partial_binomial(b, k - 2), 2**b)
    upper = moment_bound + eta * upper_power(Q(k), 5, 7) / z

    sj0 = upper_power(T, 12, 5)
    sj1 = sj0 * upper_power(1/z, 7, 5)
    denominator = 2 * max(B + h*sj0, B*z + h*sj1)
    lower = (1 + h) / denominator
    check(upper < lower, (k, m, upper, lower))
    return lower - upper


def infinite_range():
    z = Q(13, 20)
    H = C - 1 + 1/(C - 1)
    bound_t = 1/((C-2)*H)
    check(H == Q(218, 91) and bound_t == Q(637, 1308), 'H == Q(218, 91) and bound_t == Q(637, 1308)')
    check((C - 2)*(C - 1) >= 1 and (1-z)**5 <= z**12, '(C - 2)*(C - 1) >= 1 and (1-z)**5 <= z**12')
    check(bound_t**3 < z**5 and bound_t**12 < Q(9, 50)**5, 'bound_t**3 < z**5 and bound_t**12 < Q(9, 50)**5')
    h, B = Q(119, 50), Q(13, 6)
    check(H * Q(LARGE - 2, LARGE + 1) >= h, 'H * Q(LARGE - 2, LARGE + 1) >= h')
    check((1/z)**7 < 2**5 and h*Q(9, 50) < B*(1-z), '(1/z)**7 < 2**5 and h*Q(9, 50) < B*(1-z)')

    # eta <= (9/10)^k / 3. k(9/10)^k is decreasing for k >= 10.
    check(2**7 * Q(3, 4)**20 < Q(9, 10)**7, '2**7 * Q(3, 4)**20 < Q(9, 10)**7')
    tail = Q(20*LARGE, 39)*Q(9, 10)**LARGE
    upper = upper_power(Q(10, 13), 5, 3) + tail
    lower = (1 + h) / (2*(B + h*Q(9, 50)))
    check(upper < Q(647, 1000) < Q(651, 1000) < lower, 'upper < Q(647, 1000) < Q(651, 1000) < lower')
    return lower



def two_step_obstruction():
    for t in range(2, 12):
        for r in range(t, 60):
            for mu in (2*r, (20*r+6)//7):
                tags = mu - t
                old = 2*t-1
                size = comb(old,t)*comb(tags,r-t)
                center = comb(old-1,t-1)*comb(tags,r-t)
                extra = comb(old-1,t-2)*comb(tags,r-t+1)
                check(Q(size-center,size) == Q(t-1,2*t-1), 'Q(size-center,size) == Q(t-1,2*t-1)')
                check(Q(extra,size-center) == Q(mu-r,r-t+1) > 1, 'Q(extra,size-center) == Q(mu-r,r-t+1) > 1')
                check(tags*center > (r-t)*size, 'tags*center > (r-t)*size')
    for r,t in ((3,2),(3,3),(4,3)):
        old = 2*t-1
        core = (1 << old)-1
        n = old+2*r-t
        domain = {v for v in range(1 << n) if bits(v & core) <= t}
        fam = {v for v in domain if bits(v) == r and bits(v & core) == t}
        upper = {v for v in domain if bits(v) == r+1 and any(v & a == a for a in fam)}
        check(all(any((v ^ (1<<i)) not in upper for i in range(n) if v >> i & 1)
                   for v in domain if bits(v) == r+2), 'all(any((v ^ (1<<i)) not in upper for i in range(n) if v >> i & 1) for v in domain if bits(v) == r+2)')
        for x in fam:
            check(sum(not all((x ^ (1<<i)) & y for y in fam) for i in range(n) if x >> i & 1) == t, 'sum(not all((x ^ (1<<i)) & y for y in fam) for i in range(n) if x >> i & 1) == t')
        check(all(any(not (v & a) for a in fam) for v in domain if bits(v) == r and v not in fam), 'all(any(not (v & a) for a in fam) for v in domain if bits(v) == r and v not in fam)')
    print("Second upper level: zero robust extensions verified at positive diversity and covering three.")


def scalar_certificate():
    margins = [(finite_bounds(k), k) for k in range(3, LARGE)]
    margin, k = min(margins)
    check(margin > Q(147, 10000), 'margin > Q(147, 10000)')
    print(f"Ranks 3..{LARGE-1}: all {len(margins)} strict separations certified.")
    print(f"Smallest certified separation is at rank {k} and exceeds 0.0147.")
    lower = infinite_range()
    print(f"Ranks >= {LARGE}: u/t < 0.647 and u/t >= {lower} > 0.651.")



if __name__ == "__main__":
    check_rank_comparisons()
    actual_hosts()
    two_step_obstruction()
    scalar_certificate()
