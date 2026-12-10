"""Exact scalar certificate for the 20r/7 single-level star theorem.

Run with Python 3.8 or newer. Fractional powers used in upper bounds are
rounded upwards to the nearest millionth using integer comparisons.
"""

from fractions import Fraction as Q
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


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


def main():
    margins = [(finite_bounds(k), k) for k in range(3, LARGE)]
    margin, k = min(margins)
    check(margin > Q(147, 10000), 'margin > Q(147, 10000)')
    print(f"Ranks 3..{LARGE-1}: all {len(margins)} strict separations certified.")
    print(f"Smallest certified separation is at rank {k} and exceeds 0.0147.")
    lower = infinite_range()
    print(f"Ranks >= {LARGE}: u/t < 0.647 and u/t >= {lower} > 0.651.")


if __name__ == "__main__":
    main()
