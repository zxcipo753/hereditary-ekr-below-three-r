"""Exact certificate for the uniform and weighted 45r/16 theorems.

Python 3.8+, standard library. Every rank in a union is eligible. A block
of consecutive ranks is accepted only after a rational lower bound valid
on its whole range has been checked. No LP solver or input file is needed.
"""
from fractions import Fraction as F
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


GRID = 10**7
C = F(45, 16)
CUT = 400
ANCHORS = (F(0), F(1, 3), F(2, 3), F(1))
GAMMAS = (F(2), F(9, 5), F(17, 10), F(33, 20), F(81, 50), F(8, 5), F(3, 2))


def upper_root(x, p, q):
    y = x**p
    target = y.numerator * GRID**q
    lo, hi = -1, GRID
    while hi**q * y.denominator < target:
        hi *= 2
    while hi-lo > 1:
        j = (hi+lo)//2
        if j**q * y.denominator >= target:
            hi = j
        else:
            lo = j
    return F(hi, GRID)


def binom_prefix(n, end):
    v = total = 1
    for j in range(1, end+1):
        v = v*(n+1-j)//j
        total += v
    return total


def lower_cost(A, v, p, p2, sigma, weight):
    """Tangent lower bounds on the upper-face term plus a truncated quadratic."""
    check(A > 0 and 0 <= v <= F(1, 2) and p > 0 and p2 > 0 and sigma > 1, 'A > 0 and 0 <= v <= F(1, 2) and p > 0 and p2 > 0 and sigma > 1')
    kink = 1 - 1/sigma
    result = weight*A
    for anchor in ANCHORS:
        d = 1-v*(1-anchor)
        base = weight*A*(1/d+v*anchor/d**2)
        slope = p-weight*A*v/d**2
        vertex = (p2*(sigma-1)-slope)/(2*p2*sigma)
        samples = (F(0), kink, F(1), max(kink, min(F(1), vertex)))
        least = min(base+slope*g+p2*max(0, g-sigma*g*(1-g)) for g in samples)
        result = max(result, least)
    return result


def finite_interval(r, b, i, lo, hi, target=None):
    """Bounds for n=rank-i between lo and hi, with the witness size at most r."""
    A = F(b-hi-1, hi+1)
    weights = (F(1), F(1, 3)) if i else (F(1),)
    if target and all(w*A >= val for w,val in zip(weights,target)):
        return tuple(w*A for w in weights)
    if lo <= 1:
        return tuple(w*A for w in weights)
    q = 1-F(r-1, b-hi)
    if q <= 0:
        return tuple(w*A for w in weights)
    v = min(F(1, 2), F(lo, lo+1)*F(b-hi-r, b-lo-1))
    p = F(lo, b-lo-i+1)
    p2 = p*F(lo-1, b-lo-i+2)
    sigma = F(lo, lo-1)/q
    return tuple(lower_cost(A, v, p, p2, sigma, w) for w in weights)


def all_rows(r, b, i):
    top = r-i
    target = finite_interval(r, b, i, top, top)
    minima = list(target)
    pending = [(1-i, top-1)]
    while pending:
        lo, hi = pending.pop()
        if lo > hi:
            continue
        values = finite_interval(r, b, i, lo, hi, target)
        if all(a >= t for a,t in zip(values,target)):
            continue
        if lo == hi:
            minima = [min(a,b) for a,b in zip(minima,values)]
        else:
            mid = (lo+hi)//2
            pending.extend(((lo,mid),(mid+1,hi)))
    return minima


def finite(r):
    m = (45*r+15)//16
    b = m-1
    z = F(m-r, b)
    rho = F(r-1, m-2)
    check(rho**3 <= (1-rho)**7, 'rho**3 <= (1-rho)**7')
    T = F(binom_prefix(m-1,r-2),comb(m-1,r-1))/all_rows(r,m,0)[0]
    B = 1+F(binom_prefix(b-1,r-2),comb(b-1,r-1))
    h1,hv = all_rows(r,b,1)
    h = min(all_rows(r,b,0)[0],h1)
    gamma = next(g for g in GAMMAS if T**g.denominator <= z**g.numerator)
    exponent = gamma/2
    moment = upper_root(F(b*(b+1),4*(m-r)**2),exponent.numerator,exponent.denominator)
    tail = F(binom_prefix(b,r-2),2**b)
    upper = moment+tail*upper_root(F(r),3,4)/z
    check(2*T*upper <= F(2,3), '2*T*upper <= F(2,3)')
    penalty = max(0,F(3,2)*(h-hv))
    st = upper_root(T,7,3)
    lower = (1+h)/(2*max(B+penalty*st, B*z+penalty*st*upper_root(1/z,4,3)))
    check(upper < lower, (r, float(T), float(upper), float(lower)))
    return lower-upper


def asymptotic():
    # s=1/CUT bounds 1/r for every remaining rank. [lo,hi] brackets rank/r.
    s = F(1,CUT)
    full, discounted = F(253,100), F(103,100)
    A_small = (C-F(67,100)-2*s)/(F(67,100)+s)
    check(A_small >= max(full,3*discounted), 'A_small >= max(full,3*discounted)')
    for j in range(670,1000):
        lo,hi = F(j,1000),F(j+1,1000)
        A = (C-hi-2*s)/(hi+s)
        v = min(F(1,2),(1-s/lo)*(C-hi-1-s)/(C-lo+s))
        p = (lo-s)/(C-lo+2*s)
        p2 = p*(lo-2*s)/(C-lo+3*s)
        sigma = (lo-s)/(lo-2*s)/(1-1/(C-hi-s))
        check(lower_cost(A,v,p,p2,sigma,F(1)) >= full, 'lower_cost(A,v,p,p2,sigma,F(1)) >= full')
        check(lower_cost(A,v,p,p2,sigma,F(1,3)) >= discounted, 'lower_cost(A,v,p,p2,sigma,F(1,3)) >= discounted')
    z = 1-1/C
    T = 1/((C-2)*full)
    B = 1+1/(C-2)
    check((1/C)**3 <= z**7 and T**50 <= z**81, '(1/C)**3 <= z**7 and T**50 <= z**81')
    check(2**16*F(3,4)**45 < F(9,10)**16, '2**16*F(3,4)**45 < F(9,10)**16')
    upper = upper_root(1/(2*z),81,50)+F(CUT,3)/z*F(9,10)**CUT
    check(2*T*upper < F(2,3), '2*T*upper < F(2,3)')
    penalty = F(3,2)*(full-discounted)
    st = upper_root(T,7,3)
    lower = (1+full)/(2*max(B+penalty*st, B*z+penalty*st*upper_root(1/z,4,3)))
    check(upper < F(664,1000) < F(665,1000) < lower, 'upper < F(664,1000) < F(665,1000) < lower')
    return upper,lower


def scalar_obstruction():
    # At c=27/10 use the attainable limiting exponent at b/2 and
    # t=(1-1/c)^(3/2); even s_j=d_j=0 leaves overlapping bounds.
    c=F(27,10)
    z=1-1/c
    h=c-1+min(c-2,1/(c-1))
    old_t=1/((c-2)*h)
    check(z**3 < old_t**2, 'z**3 < old_t**2')
    old_lower=(1+h)/(2*(1+1/(c-2)))
    check(old_lower**2 < (1/(2*z))**3, 'old_lower**2 < (1/(2*z))**3')
    # The limiting square is for (u/t)^2 when z^alpha=1/2.
    check(F(1,2)**3 <= F(1,4), 'F(1,2)**3 <= F(1,4)')
    c=F(5,2)
    h=c-1+min(c-2,1/(c-1))
    check(h==2 and 1/((c-2)*h)==1, 'h==2 and 1/((c-2)*h)==1')
    check((1+h)/(2*(1+1/(c-2))) < 1/(2*(1-1/c)), '(1+h)/(2*(1+1/(c-2))) < 1/(2*(1-1/c))')


def main():
    scalar_obstruction()
    margins=[(finite(r),r) for r in range(3,CUT)]
    least,rank=min(margins)
    check(least > F(1,100), 'least > F(1,100)')
    print('Ranks 3..399: all active ranks and both rows verified; minimum gap exceeds 0.010 at rank',rank)
    asymptotic()
    print('Ranks >=400: 330 rank-ratio intervals plus ranks <=0.67r certified; u/t < 0.664 and u/t > 0.665.')
    print('The original one-step constants still overlap in the concentrated-binomial limit at c=2.7 and 2.5.')


if __name__ == '__main__':
    main()
