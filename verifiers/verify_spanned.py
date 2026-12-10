"""Exact checks for the spanned-pair argument at mu=9; Python standard library."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def endpoint_checks():
    check(3**2*7 < 4**3, '3**2*7 < 4**3')  # h=3/7 admits the 3/2 power.
    check(Q(3,8) < Q(5,8)**2, 'Q(3,8) < Q(5,8)**2')
    check(Q(3,8)*Q(2,7) == Q(3,28), 'Q(3,8)*Q(2,7) == Q(3,28)')
    check(comb(6,2) == 15, 'comb(6,2) == 15')
    check(6+Q(5*111,64) > 14 and Q(111,4)>14, '6+Q(5*111,64) > 14 and Q(111,4)>14')
    # The nonnegative factor 4s+1-s^2 is concave on [1,3].
    check(min(4*s+1-s*s for s in (1,3)) == 4, 'min(4*s+1-s*s for s in (1,3)) == 4')
    for s in range(4):
        check(8*s*s-(s+1)**3 == (s-1)*(4*s+1-s*s), '8*s*s-(s+1)**3 == (s-1)*(4*s+1-s*s)')
    for e in range(15,26):
        cases = [(0,15)]
        if e<=24:
            cases += [(c,15-c) for c in range(1,4 if e<=16 else 2)]
        for c,m in cases:
            check(e-m<=10, 'e-m<=10')
            check(Q(28,25)*(8*e-7*m+c)<111, 'Q(28,25)*(8*e-7*m+c)<111')
    print("exclusive-row bounds and both integer deficit endpoints verified")

def two_cover_graph():
    # With two disjoint pair covers the vertex set of any further cover may
    # be restricted to the four cross-pair labels if it hits all cross pairs.
    parts = [(0,1),(2,3)]
    cross = [(i,j) for i in parts[0] for j in parts[1]]
    covers = [p for p in combinations(range(6),2) if all(set(p)&set(e) for e in cross)]
    check(covers == parts, 'covers == parts')
    # All possible double-row sizes when |Q|>=15 and every vertex/pair
    # has degree at most 9/3; two surviving six-edge rows force 3 petals.
    checked = 0
    for a in range(10):
        for b in range(10):
            for ab in range(4):
                if max(a+ab,b+ab)>9 or a+b+ab<15:
                    continue
                check(min(a,b)>=6, 'min(a,b)>=6')
                if max(a,b)==6:
                    check(ab==3, 'ab==3')
                else:
                    check(max(a,b)>2*3, 'max(a,b)>2*3')
                checked += 1
    print("two-cover pair incidence cases =",checked)

def triple_family_check():
    # Use masks for surviving pairs and common labels during an independent
    # traversal of all subfamilies of the 20 triples on six labels.
    ground = range(6)
    edges = [sum(1<<i for i in e) for e in combinations(ground,3)]
    pairs = [sum(1<<i for i in e) for e in combinations(ground,2)]
    allowed = [sum(1<<j for j,p in enumerate(pairs) if p&e) for e in edges]
    counts = [bin(x).count("1") for x in range(1<<len(pairs))]
    equal = []
    total = 0
    def walk(i, singles, doubles, selection):
        nonlocal total
        if i==len(edges):
            total += 1
            if not singles:
                t = counts[doubles]
                check(t<=9, 't<=9')
                if t==9:
                    picked = [e for j,e in enumerate(edges) if selection>>j&1]
                    check(len(picked)==2 and not (picked[0]&picked[1]), 'len(picked)==2 and not (picked[0]&picked[1])')
                    equal.append(selection)
            return
        walk(i+1,singles,doubles,selection)
        walk(i+1,singles&edges[i],doubles&allowed[i],selection | 1<<i)
    walk(0,63,(1<<len(pairs))-1,0)
    check(total==1<<20 and len(equal)==10, 'total==1<<20 and len(equal)==10')
    print("six-label triple families =",total,"nine-cover equality families =",len(equal))

if __name__=="__main__":
    endpoint_checks()
    two_cover_graph()
    triple_family_check()
