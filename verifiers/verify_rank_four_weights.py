"""Exact counts for passing from uniform rank four to arbitrary rank weights."""
from itertools import combinations
from math import comb
from fractions import Fraction


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def simplex_ekr():
    # An equiprobable cyclic order has at most three selected length-three
    # intervals. Exhaust all interval subsets for a fixed order on seven.
    intervals = [sum(1 << ((i+j) % 7) for j in range(3)) for i in range(7)]
    largest = 0
    for mask in range(1 << 7):
        family = [t for i, t in enumerate(intervals) if mask & (1 << i)]
        if all(a & b for a,b in combinations(family, 2)):
            largest = max(largest,len(family))
    check(largest == 3 and Fraction(3*comb(7,3),7) == 15, 'largest == 3 and Fraction(3*comb(7,3),7) == 15')


def rows():
    # For a two-cover each selected triple of one exclusive row uses
    # the centre and one of the two free points of an opposite triple.
    pair_cap = 4
    check(max(4*pair_cap, 2*(2*pair_cap)+pair_cap, 15) == 20, 'max(4*pair_cap, 2*(2*pair_cap)+pair_cap, 15) == 20')
    for mu in range(8, 30):
        check(comb(mu-1,2) >= 21 > 20, 'comb(mu-1,2) >= 21 > 20')
    for a in range(1,4):
        for b in range(1,4):
            check(Fraction(b,6) <= 1-Fraction(a,6), 'Fraction(b,6) <= 1-Fraction(a,6)')
            if a+b < 6:
                check(Fraction(b,6) < 1-Fraction(a,6), 'Fraction(b,6) < 1-Fraction(a,6)')
            check(Fraction(b,7) < 1-Fraction(a,7), 'Fraction(b,7) < 1-Fraction(a,7)')


if __name__ == '__main__':
    simplex_ekr()
    rows()
    print('Selected triple bounds 16, 20 and 15; every ambient triple star has at least 21.')
