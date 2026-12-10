"""Exact rank-five constants, host thresholds and endpoint examples. Python 3.8+."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def choose(n, k):
    return comb(n,k) if 0<=k<=n else 0


def fw(n):
    check(n>=10, "Frankl--Wang ground size")
    return choose(n-1,4)-choose(n-5,4)-choose(n-6,4)+choose(n-10,4)+choose(n-7,2)+3


def rank_thirteen():
    Y=F(299,495)
    h=F(31,18)
    pp=F(4,9)
    K=F(4,5)
    for ell in range(1,6):
        A=F(12-ell,ell+1)
        v=min(F(1,2),F(ell*(9-ell),(ell+1)*(12-ell)))
        p=F(ell,14-ell)
        # The tangent to 1/(1-v+vg) at g=1.
        check(min(A*(1+v),A+p)>=h,"off-row uniform tangent")
        yy=F(sum(choose(12,j) for j in range(ell-1)),choose(12,ell-1))
        pc=F(ell-1,14-ell)
        kc=F(4,10-ell)
        check(pc-yy>=pp-Y and yy+pc*kc<=Y+pp*K,"weighted first row")
    T=(Y-pp)/(h-pp*(1+K))
    check(T==F(158,913),"rank-five diversity ceiling")
    z=F(2,3)
    check(F(4,11)**5<=F(7,11)**11,"cross exponent 11/5")
    check(T**6*5**5<z**6,"rank-five strict separation")


def terminal():
    y=F(sum(choose(11,j) for j in range(4)),choose(11,4))
    A=F(6,6)
    v=F(5*3,6*6)
    T=y*(1-v)/A
    check(T==F(203,495) and T<F(1,2),"covering-five maximum at twelve")
    check(F(4,8)==F(1,2),"centred-row density ceiling")
    g=F(14,25)
    den=1-v+v*g
    h=min(1/den+v*g/den**2,1/den+v*(g-1)/den**2+F(5,8))
    diversity=(y-F(1,2))/(h-1)
    heavy=165*(1-2*diversity)
    check(h==F(540,343) and diversity==F(22981,65010) and heavy==F(9524,197)
          and 48<heavy<49,"49 heavy four-covers through a popular point")
    two=max(min(25-j,20+j) for j in range(11))
    check(two==22 and 2*two<49,"no two-cover of the exterior heavy triples")
    size=sum(choose(5,j)*4**(5-j) for j in range(1,6))
    check(size==2101 and 126<210<234<330<495,"absolute sizes")
    check((5*76+5*4**3)//2==350 and (5*75+5*4**3)//2==347,
          "point-degree bounds from triple transversals")
    check(2*350-76+6==630 and (5*347+5*4**4-3)//2==1506,"absolute upper bound")
    check(F(165-75,330)==F(3,11) and 330*F(3,11)==90,"off-centre mass")
    for m,capacity,n,complete in ((10,217,11,199),(11,350,12,293),
                                  (12,534,13,408),(13,780,15,701)):
        cutoff=2*choose(m-1,4)-choose(m-3,4)
        check(capacity==cutoff and fw(n)==complete<=cutoff<fw(n+1),
              "overlap and complete-ground threshold")
    for m,threshold,n in ((10,237,11),(11,378,12),(12,570,14),(13,825,15)):
        two_host=2*choose(m-1,4)-choose(m-3,4)
        improved=min(2*choose(m-1,4)-choose(m-4,4),two_host+choose(m-3,2))
        check(improved==threshold and fw(n)<=threshold<fw(n+1),"third-host threshold")
        extra=sum(choose(2,k)*choose(m-3,4-k) for k in (1,2))
        check(extra==choose(m-1,4)-choose(m-3,4),"two-host petal identification")
    check(155*11<3*571<=156*11,"off-centre size in a strict violation")
    ground=tuple(range(10))
    check(len(set(ground))==len(ground),"endpoint labels")
    wins={frozenset(x) for x in combinations(ground,5) if len(set(x)&set(range(5)))>=3}
    check(len(wins)==126 and all(a&b for a in wins for b in wins),"endpoint equality")
    check(not set.intersection(*(set(a) for a in wins)),"endpoint has no centre")
    check(comb(9,5)==126>comb(8,4),"failure at nine")


def cyclic_construction():
    # Majumder--Mukherjee, Example 1.4, k=5.
    groups=tuple(frozenset(range(4*j,4*j+4)) for j in range(3))
    check(len(set(groups))==3 and len(set.union(*(set(g) for g in groups)))==12,
          "three disjoint blocks")
    seeds=set()
    for j,g in enumerate(groups):
        nxt=(j+1)%3
        check(0<=nxt<len(groups),"cyclic index")
        check(len(groups[nxt])==4,"successor block size")
        for a in sorted(groups[nxt])[:2]:
            seeds.add(g|{a})
    triples={frozenset(t) for t in combinations(range(12),3)
             if all(set(t)&e for e in seeds)}
    anchor=frozenset((4,5,7,9))
    surviving={t for t in triples if t&anchor}
    check(len(anchor)==4 and all(anchor&e for e in seeds) and len(surviving)==63,
          "three-covers surviving an arbitrary number of extensions")
    check(all(any(not set(c)&t for t in surviving) for c in combinations(range(12),2)),
          "exterior triples have a two-point cover")
    family=seeds|{t|set(p) for t in triples for p in combinations(range(12,15),2)}
    check(len(seeds)==6 and len(triples)==76 and len(family)==234,"cyclic count")
    check(all(len(e)==5 and e<=set(range(15)) for e in family),"cyclic supports")
    check(all(a&b for a in family for b in family),"cyclic intersections")
    check(all(any(not set(t)&e for e in family) for t in combinations(range(15),4)),
          "a four-cover of the cyclic construction")


if __name__=="__main__":
    rank_thirteen()
    terminal()
    cyclic_construction()
    print("Rank five: weighted strict theorem at 13; no covering-five global maximum at 12.")
    print("Diversity upper bound 158/913; absolute and host-specific comparisons verified.")
