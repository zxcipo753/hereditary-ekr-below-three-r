"""Exact flag-complex tests. Run with Python 3.8+; no external packages."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0

def simplex_gram(facet, r, target):
    faces = [frozenset(a) for a in combinations(sorted(facet), r)]
    n = len(facet)
    star = choose(n - 1, r - 1)
    check(target >= star and n >= 2 * r, 'target >= star and n >= 2 * r')
    weight = Q(len(faces) - star, choose(n - r, r))
    gram = [[Q(target * (a == b) - 1) + (weight if a.isdisjoint(b) else 0)
             for b in faces] for a in faces]
    return faces, gram

def glue(faces, gram, inserted, patch, point, t):
    left = [i for i, a in enumerate(faces) if point in a]
    right = [i for i, b in enumerate(inserted) if point in b]
    check(0 < len(left) < t and 0 < len(right) <= t - len(left), '0 < len(left) < t and 0 < len(right) <= t - len(left)')
    first = [sum(row[i] for i in left) / (t - len(left)) for row in gram]
    second = [sum(row[i] for i in right) / (t - len(right)) for row in patch]
    cross = [[-x * y for y in second] for x in first]
    merged = [row + extra for row, extra in zip(gram, cross)]
    merged.extend([list(extra) + row for extra, row in zip(zip(*cross), patch)])
    return faces + inserted, merged

def positive_semidefinite(matrix):
    scale = 1
    for row in matrix:
        for x in row:
            scale = scale * x.denominator // gcd(scale, x.denominator)
    a = [[int(x * scale) for x in row] for row in matrix]
    previous = 1
    while a:
        check(all(row[i] >= 0 for i, row in enumerate(a)), 'all(row[i] >= 0 for i, row in enumerate(a))')
        pivot = next((i for i, row in enumerate(a) if row[i]), None)
        if pivot is None:
            check(not any(any(row) for row in a), 'not any(any(row) for row in a)')
            return
        a[0], a[pivot] = a[pivot], a[0]
        for row in a:
            row[0], row[pivot] = row[pivot], row[0]
        lead = a[0][0]
        reduced = []
        for i in range(1, len(a)):
            row = []
            for j in range(1, len(a)):
                val, rem = divmod(lead * a[i][j] - a[i][0] * a[0][j], previous)
                check(rem == 0, 'rem == 0')
                row.append(val)
            reduced.append(row)
        a, previous = reduced, lead

def test_gluing():
    instances = [
        (2, ((0,1,2,3), (3,4,5,6,7), (7,8,9,10), (3,11,12,13))),
        (3, ((0,1,2,3,4,5), (5,6,7,8,9,10), (10,11,12,13,14,15))),
    ]
    for r, blocks in instances:
        all_faces = [frozenset(x) for f in blocks for x in combinations(f, r)]
        t = max(sum(x in a for a in all_faces) for x in set.union(*map(set, blocks)))
        seen = set(blocks[0])
        faces, gram = simplex_gram(blocks[0], r, t)
        for facet in blocks[1:]:
            shared = seen.intersection(facet)
            check(len(shared) == 1, 'len(shared) == 1')
            new, patch = simplex_gram(facet, r, t)
            faces, gram = glue(faces, gram, new, patch, shared.pop(), t)
            seen.update(facet)
        check(len(faces) == len(set(faces)), 'len(faces) == len(set(faces))')
        check(all(gram[i][i] == t-1 for i in range(len(faces))), 'all(gram[i][i] == t-1 for i in range(len(faces)))')
        for i, a in enumerate(faces):
            for j, b in enumerate(faces[:i]):
                check(gram[i][j] == gram[j][i], 'gram[i][j] == gram[j][i]')
                if a & b:
                    check(gram[i][j] == -1, 'gram[i][j] == -1')
        positive_semidefinite(gram)
        print("block graph: r =", r, "faces =", len(faces), "theta = Delta =", t)

def fall_ratio(k, m, j):
    # (k)_j / (m-k)_j, j <= k <= m/2.
    return Q(choose(k, j), choose(m-k, j))

def one_clique_endpoint():
    # lambda_j is the eigenvalue on harmonic degree j of KG(2s+1,s).
    for s in range(1,81):
        m, r = 2*s+1, s+1
        h = choose(m,s)
        for q in (2,3,4,7,15):
            t = choose(m-1,r-1)+q*choose(m-1,s-1)
            check(m*t == h*(r+q*s), 'm*t == h*(r+q*s)')
            w,u = Q(t,q), Q(t,q*s)
            check(q*w == t and w+(q-1)*s*u == t, 'q*w == t and w+(q-1)*s*u == t')
            for j in range(s+1):
                lam = (-1)**j*(s+1-j)
                check(t-u*lam >= 0, 't-u*lam >= 0')
                if j:
                    check(t*(t+(q-1)*u*lam)-q*w*w >= 0, 't*(t+(q-1)*u*lam)-q*w*w >= 0')
            v0 = t-h
            v1 = w-h
            v2 = t+(q-1)*u*(s+1)-q*h
            check(v0>0 and v0*r+q*v1*s==0 and v1*r+v2*s==0, 'v0>0 and v0*r+q*v1*s==0 and v1*r+v2*s==0')
    for r,q in ((2,2),(3,3)):
        s = r-1
        m = 2*s+1
        return_rows = [frozenset(x) for x in combinations(range(m),s)]
        faces = [(frozenset(range(m))-x, -1, x) for x in return_rows]
        faces += [(x | {m+a},a,x) for a in range(q) for x in return_rows]
        t = choose(m-1,r-1)+q*choose(m-1,s-1)
        gram = []
        for f,a,x in faces:
            row = []
            for g,b,y in faces:
                val = Q(t*(f==g)-1)
                if f.isdisjoint(g):
                    check(a != b, 'a != b')
                    val += Q(t,q) if min(a,b)<0 else Q(t,q*s)
                row.append(val)
            gram.append(row)
        positive_semidefinite(gram)
    print("one conflict clique at mu=2r: 400 exact harmonic checks, two full Gram PSD checks")

def completion():
    old, helpers, tags, arc, r = 13, 2, 337, 294, 150
    check(arc >= tags//2 + 1, 'arc >= tags//2 + 1')
    check(max(min((i-j)%tags, (j-i)%tags) for i in range(tags) for j in range(tags)) < arc, 'max(min((i-j)%tags, (j-i)%tags) for i in range(tags) for j in range(tags)) < arc')
    m = old + tags
    types = [(r, 0), (r-1, 1)]
    weight = [comb(m,k)*comb(helpers,a) for k,a in types]
    delta = comb(m-1,r-1) + 2*comb(m-1,r-2)
    check(sum(Q(w*k,m) for w,(k,a) in zip(weight,types)) == delta, 'sum(Q(w*k,m) for w,(k,a) in zip(weight,types)) == delta')
    check(comb(m,r-1) < delta, 'comb(m,r-1) < delta')
    count = 0
    for j in range(r+1):
        for l in range(2):
            if j+l == 0:
                continue
            ev = [(w, fall_ratio(k,m,j)*fall_ratio(a,helpers,l))
                  for w,(k,a) in zip(weight,types) if k >= j and a >= l]
            if not ev:
                continue
            if (j+l)%2:
                check(sum(w*d/(1+d) for w,d in ev) <= delta, 'sum(w*d/(1+d) for w,d in ev) <= delta')
            else:
                check(all(d <= 1 for w,d in ev), 'all(d <= 1 for w,d in ev)')
            count += 1
    print("flag completion: vertices =", m+2, "mu =", m+1, "r =", r,
          "nonconstant harmonic blocks =", count)

def nonnegative_cubic(row, depth=0):
    if min(row) >= 0:
        return
    a,b,c,d = row
    mid = a+3*b+3*c+d
    check(mid >= 0 and depth < 12, 'mid >= 0 and depth < 12')
    nonnegative_cubic((8*a,4*(a+b),2*(a+2*b+c),mid), depth+1)
    nonnegative_cubic((mid,2*(b+2*c+d),4*(c+d),8*d), depth+1)

def majority_barrier(max_n=64):
    # abscissa j is the number of old labels allowed by all selected auxiliaries.
    # Use a common power-of-two scale at each n for P(U), E[S 1_U], E[S^2 1_U].
    pairs = 0
    for n in range(2, max_n+1):
        scale = 1 << (n+1)
        high = []
        for j in range(n+1):
            numerators = [sum(comb(j,s)*s**i * (2 if 2*s>n else int(2*s==n))
                              for s in range(j+1)) << (n-j) for i in range(3)]
            high.append(numerators)
        # 8 n scale times (1-E_a S / n)(E_b S^2 - E_b S E_c S)
        # minus 8 n scale times the tilted contribution of the majority family.
        def entry(a,b,c):
            h0,h1,h2 = high[a]
            return ((2*n-a)*b*(b+1-c)*scale
                    - 8*n*h2 + 8*n*b*h1 - 2*n*b*c*h0)
        for a in range(n+1):
            for b in range(a,n+1):
                coeffs = [entry(i,j,k)+entry(j,k,i)+entry(k,i,j)
                          for i,j,k in ((a,a,a),(a,a,b),(a,b,b),(b,b,b))]
                nonnegative_cubic(coeffs)
                pairs += 1
    print("balanced limiting helper models: all old ground sizes 2..%d," % max_n,
          pairs, "pairs of conditional binomial laws, all mixture weights")

def selector_rows(n,b,copies,r,m,v,many):
    # The two families of auxiliary vertices are cliques in the conflict graph.
    # A regular orbit of b-subsets of the old labels has size n/gcd(n,b).
    check(0 < b < n and 0 < m < v, "Selector neighbourhoods must be nonempty proper subsets")
    check(copies > 0 and many > 0, "Both selector multiplicities must be positive")
    rotations = n // gcd(n,b)
    rows = []
    for a,d in product(range(2),repeat=2):
        for s in range((b if a else n)+1):
            k = r-s-a-d
            old = (rotations*copies*choose(b,s)) if a else choose(n,s)
            tag = (v*many*choose(m,k)) if d else choose(v,k)
            if old*tag:
                check(0 < k < v, "An occupied Gram row requires 0 < k < v")
                rows.append((s,k,a,d,old*tag))
    return rows,rotations*copies,v*many

def selector_score(n,b,h,r,m,v,many):
    rows, htotal, ltotal = selector_rows(n,b,h,r,m,v,many)
    t = sum(Q(w*s,n) for s,k,a,d,w in rows)
    tagstar = sum(Q(w*k,v) for s,k,a,d,w in rows)
    star_h = sum(Q(w*a,htotal) for s,k,a,d,w in rows)
    star_l = sum(Q(w*d,ltotal) for s,k,a,d,w in rows)
    if t < max(tagstar,star_h,star_l):
        return None
    total_v = 0
    for s,k,a,d,w in rows:
        c = Q(v-k,k)
        # The improvement on a complementary-pair orientation in the old middle
        # layer is included with its exact half frequency.
        high = Q(1) if 2*s>n else Q(1,2) if 2*s==n else Q(0)
        low_value = (n-s)*s-c*s*s
        optimal = Q((n-s)**2,c)-(n-s)*s
        total_v += w*((1-high)*low_value+high*optimal)
    return total_v/t

def selector_tests():
    cases = 0
    for n,b in ((5,2),(7,4),(9,5),(11,4),(13,5),(13,11),(25,10),(39,17)):
        for r,h in product((48,80,150),(1,4,16)):
            m = 2*r-b-2
            # Select an old-star-dominant tag size for each actual graph.
            lo,hi = m+1, 4*r
            while lo < hi:
                v = (lo+hi)//2
                cert = selector_score(n,b,h,r,m,v,1 << (2*(v-m)))
                if cert is None:
                    lo=v+1
                else:
                    hi=v
            v = lo
            cert = selector_score(n,b,h,r,m,v,1 << (2*(v-m)))
            if cert is None:
                continue
            check(cert < 0, 'cert < 0')
            check(min(n,b+1) + min(v,m+1) == 2*r, 'min(n,b+1) + min(v,m+1) == 2*r')
            cases += 1
    check(cases > 0, 'cases > 0')
    print("finite flag selector joins: old star maximal and V<0 on", cases,
          "chosen graphs at mu=2r")

if __name__ == "__main__":
    test_gluing()
    completion()
    one_clique_endpoint()
    majority_barrier()
    selector_tests()
