"""Exact limiting two-deletion feasibility at c=14/5. Standard library only."""

from fractions import Fraction


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    f = Fraction
    c = f(45, 16)
    z = 1 - 1/c
    budget = 1/(c-2)
    credit = c-1 + min(c-2, 1/(c-1))
    t, s, ratio = f(1, 2), f(9, 50), f(33, 50)
    check(credit*t <= budget, "Initial one-deletion budget")
    check((1+credit)*t <= 2*t*ratio*(1+budget+credit*s), "Deleted one-deletion budget")
    check(t**5 > z**8 and s**5 < (1/c)**8 and ratio**5 < (1/(2*z))**8,
          "Density bounds at 45/16")
    c = f(14, 5)
    z = 1 - 1 / c
    a = c - 1
    p = 1 / a
    v = (c - 2) / a
    budget = 1 / (c - 2)
    check(budget == p / (1 - p), 'budget == p / (1 - p)')

    def upper(g):
        return a / (1 - v + v * g)

    def covers(g):
        return p * g + p * p * max(0, g - g * (1 - g) / v)

    t = f(49, 100)
    density_ratio = f(133, 200)
    u = t * density_ratio
    s = f(189, 1000)
    off = f(2, 3)
    through = f(1, 3)
    check(0 < s < t < 1 and 0 < 2 * u < 1, '0 < s < t < 1 and 0 < 2 * u < 1')
    off_cost = upper(off) + covers(off)
    through_cost = (1 - 2 * u) * upper(through) + covers(through)
    original = t * off_cost + (1 - t) * covers(f(0))
    deletion = t + (t - s) * off_cost + s * through_cost
    check(budget - original == f(44273, 5589000), 'budget - original == f(44273, 5589000)')
    check(2 * u * (1 + budget) - deletion == f(52835370301, 5309550000000), '2 * u * (1 + budget) - deletion == f(52835370301, 5309550000000)')

    numerator, denominator = 323, 200
    check(t**denominator > z**numerator, 't**denominator > z**numerator')
    check(s**denominator < (1 / c)**numerator, 's**denominator < (1 / c)**numerator')
    check(density_ratio**denominator < (1 / (2 * z))**numerator, 'density_ratio**denominator < (1 / (2 * z))**numerator')

    for selected, good in [(t, off), (1 - t, f(0)), (t - s, off), (s, through)]:
        check(selected * (1 - good) <= (1 - selected) / (c - 2), 'selected * (1 - good) <= (1 - selected) / (c - 2)')
    check(1 - t < 1 / (c - 1), '1 - t < 1 / (c - 1)')
    through = f(5, 9)
    shared_good = ((t - s) * off + s * through) / t
    check(shared_good == f(131, 210), 'shared_good == f(131, 210)')
    shared = (t - s) * off_cost + s * (upper(through) + covers(through))
    check(shared >= t * (upper(shared_good) + covers(shared_good)), 'shared >= t * (upper(shared_good) + covers(shared_good))')
    check(budget - shared == f(17197987, 3632850000), 'budget - shared == f(17197987, 3632850000)')
    shared_deleted = t + shared - 2 * u * s * upper(through)
    check(2 * u * (1 + budget) - shared_deleted == f(133356860903, 18164250000000), '2 * u * (1 + budget) - shared_deleted == f(133356860903, 18164250000000)')
    check(f(45, 16) - c == f(1, 80), 'f(45, 16) - c == f(1, 80)')
    print('All scalar bounds hold with slack at c=14/5; distance from 45/16 is 1/80.')


if __name__ == '__main__':
    main()
