"""Exact combinatorial checks for the finite rank-four endpoint reduction."""
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, isqrt


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def incidence_patterns(edge_count):
    """Multisets of membership masks of labels in distinct labelled triples."""
    masks = [s for s in range(1,1<<edge_count) if s & (s-1)]
    def generate(i, remaining, labels):
        if i == len(masks):
            filled = tuple(labels+[1<<j for j in range(edge_count) for _ in range(remaining[j])])
            if all(any(bool(s & (1<<a)) != bool(s & (1<<b)) for s in filled)
                   for a,b in combinations(range(edge_count),2)):
                yield filled
            return
        s = masks[i]
        affected = [j for j in range(edge_count) if s & (1<<j)]
        for copies in range(1+min(remaining[j] for j in affected)):
            rest = [v-copies*((s>>j)&1) for j,v in enumerate(remaining)]
            yield from generate(i+1, rest, labels+[s]*copies)
    yield from generate(0,[3]*edge_count,[])

def hitting_leaves(labels, edge_count):
    @lru_cache(None)
    def count(unhit, depth):
        if not unhit:
            return factorial(6-depth)//factorial(3)
        if depth == 3:
            return 0
        width = 6-depth
        next_values = [count(unhit & ~x,depth+1) for x in labels if x & unhit]
        next_values += [count(unhit,depth+1)]*width
        return sum(sorted(next_values,reverse=True)[:width])
    return count((1<<edge_count)-1,0)

def exposure():
    for k, expected in enumerate((1,3,29,666),1):
        count, maximum = 0,0
        for p in incidence_patterns(k):
            count += 1
            maximum = max(maximum,hitting_leaves(p,k))
        check(count==expected and maximum==120-6*k, 'count==expected and maximum==120-6*k')
        print("distinct opposite triples =",k,"label-incidence patterns =",count,
              "maximum successful leaves out of 120 =",maximum)

def triangle_bounds(maximum):
    bound = [0]
    for s in range(1,maximum+1):
        bound.append(max(bound[s-d]+comb(d,2) for d in range(1,s+1) if comb(d+1,2)<=s))
    return bound

def cutoffs():
    for heavy, expected in (([7,11,21,25,44,50],(1,8,1)),([7,25,42,52],(3,12,3))):
        sizes=[]
        for k in (2,3,4):
            masks=[sum(1<<i for i in v) for v in combinations(range(6),k)]
            sizes.append(sum(all(v&T for T in heavy) and not any(v&T==T for T in heavy)
                             for v in masks))
        check(tuple(sizes)==expected, 'tuple(sizes)==expected')
        extra=sum(s*c for s,c in zip(sizes,(8,4,1)))
        check((7*extra-len(heavy))//(7-len(heavy)) == (281 if len(heavy)==6 else 173), '(7*extra-len(heavy))//(7-len(heavy)) == (281 if len(heavy)==6 else 173)')
    # In the Pasch case pairwise two-row totals are at most 9, so for some
    # choice of the omitted pair the other two rows have at most 8 members.
    for a in range(9):
        for b in range(9):
            for c in range(9):
                if max(a+b,a+c,b+c)<=9:
                    check(min(a+b,a+c,b+c)<=8, 'min(a+b,a+c,b+c)<=8')
    triangles = triangle_bounds(40)
    maxima = [0]*4
    for e in range(2,25):
        for h in range(4):
            if e>=15 and h>=2:
                continue
            covers = (4-h)**2
            if h==0 and e>=17:
                covers=12
            if h==1 and e>=15:
                covers=3 if e<=16 else 1
            if h==3 and e>=3:
                covers=0
            for missing in range(max(1,comb(6-h,2)-covers),e):
                edges=missing+covers
                outside=(2*edges)//(5-h)
                pair_degree=edges+h*outside+comb(h,2)
                outside_triples=0 if h==3 and e>=4 else triangles[edges]
                bad=outside_triples+h*edges+comb(h,2)*outside+comb(h,3)
                t=e-missing
                # Zero, one to three, or at least four in the smaller exclusive row.
                cap=max(36*e, pair_degree+max(20*(t+1), 10*t+15*bad, 8*t+16*bad))
                maxima[h]=max(maxima[h],cap)
    check(maxima == [1275,1036,1104,1327], 'maxima == [1275,1036,1104,1327]')
    check(36*24==864 and 20*(24+1)==500, '36*24==864 and 20*(24+1)==500')
    size=max(maxima)
    support=6+6*size+24
    check(size==1327 and support==7992 and 6*683+30==4128, 'size==1327 and support==7992 and 6*683+30==4128')
    compressed=0
    for n in range(36,684):
        limit=n*(19+(n-1)//7)
        degeneracy=(isqrt(1+4*limit)-1)//2
        check(degeneracy*(degeneracy+1)<=limit<(degeneracy+1)*(degeneracy+2), 'degeneracy*(degeneracy+1)<=limit<(degeneracy+1)*(degeneracy+2)')
        compressed=max(compressed,47+175*n//((n+1)//2)+degeneracy)
    check(compressed==677, 'compressed==677')
    print("compressed hereditary ground cutoff from N<=683 =",compressed)
    print("family-size cutoffs by common defect intersection =",maxima)
    print("overall selected-size, maximum-star and ground cutoffs =",size,size-1,support)

if __name__=="__main__":
    exposure()
    cutoffs()
