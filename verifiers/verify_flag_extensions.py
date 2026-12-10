"""Independent integer checks for a single conflict clique and bipartite facet intersections."""
from itertools import combinations
from math import comb
from collections import Counter


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def mask(vertices):
    return sum(1 << i for i in vertices)

def faces(facet, r):
    return [mask(a) for a in combinations(sorted(facet), r)]

def simplex_check(m, r):
    t, size, degree = comb(m-1,r-1), comb(m,r), comb(m-r,r)
    for j in range(1,r+1):
        eig = (-1)**j * comb(m-r-j,r-j)
        check(degree*t + (size-t)*eig >= 0, 'degree*t + (size-t)*eig >= 0')
    return t

def clique_check():
    # Check the claimed Johnson eigenvalue on a nonzero vector at every degree.
    # The test function is the product of j disjoint first differences.
    for s in range(1,6):
        m = 2*s+1
        level = faces(range(m),s)
        for j in range(s+1):
            values = []
            for x in level:
                val = 1
                for i in range(j):
                    val *= ((x >> (2*i)) & 1)-((x >> (2*i+1)) & 1)
                values.append(val)
            eig = (-1)**j*(s+1-j)
            check(any(values), 'any(values)')
            for x,val in zip(level,values):
                check(sum(v for y,v in zip(level,values) if x & y == 0) == eig*val, 'sum(v for y,v in zip(level,values) if x & y == 0) == eig*val')
    # Every row of the integer-scaled dual annihilates each maximum-star vector.
    s, q = 3, 4
    m = 2*s+1
    labels = range(m)
    t = comb(m-1,s)+q*comb(m-1,s-1)
    ground = (1 << m)-1
    old = faces(labels,s)
    sets = [ground ^ a for a in old]+[a | 1 << (m+c) for c in range(q) for a in old]
    for a in sets:
        for x in labels:
            weight = 0
            for b in sets:
                if (b>>x)&1 and not a&b:
                    weight += t*s if (a<=ground or b<=ground) else t
            check(weight == (0 if (a>>x)&1 else q*s*t), 'weight == (0 if (a>>x)&1 else q*s*t)')
    count_equations = len(sets)*m
    # Symbolic signs with positive denominators cleared.
    for s in range(1,101):
        for q in (2,3,5,250):
            h = comb(2*s+1,s)
            t = comb(2*s,s)+q*comb(2*s,s-1)
            check((2*s+1)*t == h*(s+1+q*s), '(2*s+1)*t == h*(s+1+q*s)')
            check(t-h > 0, 't-h > 0')
            for j in range(s+1):
                eig = (-1)**j*(s+1-j)
                check(q*s-eig >= 0, 'q*s-eig >= 0')
                if j:
                    check((q-1)*(s+eig) >= 0, '(q-1)*(s+eig) >= 0')
    print("single clique: harmonic vectors at s=1..5,", count_equations, "star equations, 400 parameter pairs")

def assemble(edges, orders):
    blocks = [set() for _ in orders]
    counter = 0
    for u,v,k in edges:
        shared = set(range(counter,counter+k))
        counter += k
        blocks[u].update(shared)
        blocks[v].update(shared)
    for block, m in zip(blocks,orders):
        private = m-len(block)
        check(private >= 0, 'private >= 0')
        block.update(range(counter,counter+private))
        counter += private
    return blocks

def bipartite_check(r,left,edges,orders):
    blocks = assemble(edges, orders)
    layers = [faces(f,r) for f in blocks]
    all_faces = [a for layer in layers for a in layer]
    check(len(set(all_faces)) == len(all_faces), 'len(set(all_faces)) == len(all_faces)')
    counts = Counter(x for f in all_faces for x in range(f.bit_length()) if (f>>x)&1)
    t = max(counts.values())
    demands = [simplex_check(len(f),r) for f in blocks]
    check(max(max(demands),max(demands[u]+demands[v] for u,v,_ in edges)) == t, 'max(max(demands),max(demands[u]+demands[v] for u,v,_ in edges)) == t')
    intervals = [(0,d) if i in left else (t-d,t) for i,d in enumerate(demands)]
    check(all(b-a == d for (a,b),d in zip(intervals,demands)), 'all(b-a == d for (a,b),d in zip(intervals,demands))')
    cuts = sorted(set(x for interval in intervals for x in interval))
    for a,b in zip(cuts,cuts[1:]):
        simultaneous = [i for i,(l,u) in enumerate(intervals) if l<=a < b<=u]
        check(all(blocks[i].isdisjoint(blocks[j]) for i,j in combinations(simultaneous,2)), 'all(blocks[i].isdisjoint(blocks[j]) for i,j in combinations(simultaneous,2))')
    residents = {x:frozenset(i for i,f in enumerate(blocks) if x in f) for x in counts}
    check(max(map(len,residents.values())) <= 2, 'max(map(len,residents.values())) <= 2')
    # If pairwise-intersecting sets of at most two facet indices lack a common
    # index, three of them already form the three edges of a triangle.
    for a,b,c in combinations(set(residents.values()),3):
        check(not (a&b and b&c and c&a) or a&b&c, 'not (a&b and b&c and c&a) or a&b&c')
    print("bipartite facets: r =",r, "facets =",len(blocks),"r-faces =",len(all_faces), "theta =",t)

if __name__ == "__main__":
    clique_check()
    bipartite_check(3,{0,2},[(0,1,2),(1,2,1),(2,3,2),(3,0,1)],[6,7,6,8])
    bipartite_check(4,{0,1,2},[(i,j,1+(i+j)%3) for i in range(3) for j in range(3,6)],
                    [8,9,8,10,8,9])
