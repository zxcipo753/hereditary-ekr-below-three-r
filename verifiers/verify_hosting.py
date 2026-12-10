"""Finite counts in the rank-four hosting and eight-point equality arguments."""
from itertools import combinations, product
from math import comb


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def binomial(n, k):
    return comb(n,k) if n >= k >= 0 else 0


def frankl_wang(n):
    return (comb(n-1,3)-binomial(n-4,3)-binomial(n-5,3)
            +binomial(n-8,3)+binomial(n-6,1)+3)


def facets():
    for n in range(9,21):
        check(frankl_wang(n)==13*n-69, 'frankl_wang(n)==13*n-69')
    check(frankl_wang(9)<56 and frankl_wang(11)<77, 'frankl_wang(9)<56 and frankl_wang(11)<77')
    for overlap in range(1,9):
        pair=2*comb(8,3)-binomial(overlap-1,3)
        if overlap<=4:
            check(pair>=111, 'pair>=111')
        elif overlap<8:
            check(pair+comb(7,2)>110, 'pair+comb(7,2)>110')
            check(frankl_wang(18-overlap)<pair, 'frankl_wang(18-overlap)<pair')
    # Three rank-nine sunflower petals and an eight-point core use eleven labels.
    check(comb(7,3)+4*comb(7,2)>110, 'comb(7,3)+4*comb(7,2)>110')
    # Contributions of a singleton row and the opposite pair row according
    # to its tail covering number. With >=2 high rows, every high row <=27.
    cases=[]
    for types in product((1,2,3),repeat=3):
        high=types.count(3)
        cost=sum({1:24,2:33,3:27 if high>=2 else 36}[j] for j in types)+4
        cases.append(cost)
    check(max(cases)==106, 'max(cases)==106')


def endpoint():
    ground=frozenset(range(8))
    core=frozenset(range(5))
    faces=[frozenset(a) for a in combinations(ground,4)]

    def covers(family, k):
        return {frozenset(t) for t in combinations(ground,k)
                if all(set(t)&a for a in family)}

    for ranks, tau in (((3,4),3),((1,2),2),((1,3),3),((2,4),4)):
        family={a for a in faces if len(a&core) in ranks}
        check(len(family)==35, 'len(family)==35')
        check(all((a in family) != (ground-a in family) for a in faces), 'all((a in family) != (ground-a in family) for a in faces)')
        check(not covers(family,tau-1) and covers(family,tau), 'not covers(family,tau-1) and covers(family,tau)')
        if ranks==(3,4):
            check(covers(family,3)=={frozenset(t) for t in combinations(core,3)}, 'covers(family,3)=={frozenset(t) for t in combinations(core,3)}')
        if ranks in ((3,4),(1,3)):
            degrees=sorted(sum(v in a for a in family) for v in ground)
            check(degrees==([10]*3+[22]*5 if ranks==(3,4) else [15]*3+[19]*5), 'degrees==([10]*3+[22]*5 if ranks==(3,4) else [15]*3+[19]*5)')
    print('Eight-point simplex: 35 complementary pairs; symmetric choices have tau 3,2,3,4.')
    print('Five-point majority: exactly 10 minimum triple covers; alternative tau-three extremizer verified.')


if __name__=='__main__':
    facets()
    endpoint()
    print('Nine-facet overlaps, complete-ground bounds, and the four-extension cap of 106 passed.')
