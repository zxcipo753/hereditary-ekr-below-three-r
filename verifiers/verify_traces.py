"""Rational dual certificates for three rank-five trace conditions."""
from fractions import Fraction as F
from itertools import combinations, permutations, product


def check(cond,msg):
    if not cond:
        raise RuntimeError(msg)


def pop(x):
    return bin(x).count("1")


def image(x,perm):
    check(0<=x<1<<len(perm),"mask outside the permutation domain")
    return sum(1<<v for j,v in enumerate(perm) if x&(1<<j))


def symmetries(q):
    if q==7:
        group=[tuple(((a if x&1 else 0)^(b if x&2 else 0)^(c if x&4 else 0))-1
                     for x in range(1,8)) for a,b,c in permutations(range(1,8),3)
               if a^b!=c]
        lines={sum(1<<(i-1) for i in (a,b,a^b)) for a,b in combinations(range(1,8),2)}
        win=lambda x:any(x&y==y for y in lines)
    elif q==8:
        group=[tuple((j+k)%8 for j in range(8)) for k in range(8)]
        bases={image(23,g) for g in group}
        win=lambda x:pop(x)>=5 or x in bases
    else:
        check(q==9,"unexpected trace support")
        group=[tuple(range(9)),(1,0,2,3,4,5,6,7,8),(0,2,1,3,4,5,6,7,8),
               (3,4,5,0,1,2,6,7,8),(3,4,5,6,7,8,0,1,2)]
        win=lambda x:sum(pop(x&(7<<j))>=2 for j in (0,3,6))>=2
    check(len(set(group))==len(group) and all(set(g)==set(range(q)) and len(g)==q for g in group),
          "invalid or duplicate permutations")
    winning={x for x in range(1<<q) if win(x)}
    check(all(x&y for x in winning for y in winning),"trace condition is not intersecting")
    if q in (7,9):
        full=(1<<q)-1
        check(all((x in winning)!=((full^x) in winning) for x in range(1<<q)),
              "complementary trace self-duality")
        minimal={x for x in winning if all(x^(1<<j) not in winning
                                           for j in range(q) if x&(1<<j))}
        check(len(minimal)==(7 if q==7 else 27),"number of minimal winning traces")
    return group,winning


def orbits(q,gens):
    remaining={x for x in range(1<<q) if pop(x)<=5}
    result=[]
    while remaining:
        seed=min(remaining)
        orbit={seed}
        queue=[seed]
        while queue:
            x=queue.pop()
            for g in gens:
                y=image(x,g)
                if y not in orbit:
                    orbit.add(y)
                    queue.append(y)
        check(orbit<=remaining,"overlapping trace orbits")
        remaining-=orbit
        result.append(orbit)
    return result


def verify(q,m,star,rows):
    group,win=symmetries(q)
    check(len({(p,v,i) for p,v,i,_ in rows})==len(rows),"duplicate dual rows")
    for p,v,i,z in rows:
        check(0<p<=v<1<<q and p&v==p and 0<=i<q and p&(1<<i) and
              1<=pop(p)<=5 and m-5-pop(v)+pop(p)>0 and F(z)>=0,"illegal dual row")
    for orbit in orbits(q,group):
        check(not orbit&win or orbit<=win,"non-invariant trace objective")
        lhs=F(star)*sum(pop(x) for x in orbit)
        for p,v,i,z in rows:
            plus=sum((x&v)==p for x in orbit)
            minus=sum((x&v)==(p^(1<<i)) for x in orbit)
            lhs+=F(z)*((m-5-pop(v)+pop(p))*plus-(6-pop(p))*minus)
        check(lhs>=len(orbit&win),"dual misses a trace orbit")
    print("Trace support",q,"minimum facet",m,"upper ratio",q*F(star))


if __name__=="__main__":
    verify(7,10,"1/7",(
        (7,7,0,"2/13"),
        (25,31,0,"14/13"),
        (50,63,1,"10/13"),
        (120,127,3,"1/13"),
        (116,127,2,"18/13"),
    ))
    verify(7,11,"5/42",(
        (6,7,1,"895/8496"),
        (7,15,0,"89/1062"),
        (25,31,0,"581/472"),
        (60,63,2,"235/1062"),
        (116,127,2,"217/236"),
        (96,127,5,"875/8496"),
    ))
    verify(8,10,"3/40",(
        (11,11,0,"1081/10000"),
        (13,13,2,"1023/10000"),
        (14,15,3,"381/2000"),
        (11,15,1,"163/5000"),
        (21,29,2,"1063/10000"),
        (39,39,0,"1543/10000"),
        (43,43,1,"129/1000"),
        (15,47,1,"763/5000"),
        (51,51,1,"119/2500"),
        (49,51,0,"119/2500"),
        (53,53,4,"39/500"),
        (49,53,4,"139/2500"),
        (59,59,4,"28/25"),
        (45,61,0,"3129/10000"),
        (30,63,4,"1143/10000"),
        (27,63,0,"713/10000"),
        (87,87,4,"9273/10000"),
        (83,87,4,"2861/10000"),
        (23,87,4,"4451/5000"),
        (81,91,6,"421/5000"),
        (91,95,0,"9773/10000"),
        (85,95,6,"247/5000"),
        (24,95,3,"1429/10000"),
        (79,111,1,"3439/2500"),
        (46,111,2,"1073/2000"),
        (110,127,5,"1307/5000"),
        (242,255,5,"2823/10000"),
    ))
    verify(8,11,"1/20",(
        (11,15,1,"38/625"),
        (23,23,1,"361/5000"),
        (23,23,2,"1033/5000"),
        (25,25,0,"281/10000"),
        (25,25,3,"789/10000"),
        (39,39,2,"321/625"),
        (46,47,5,"6141/10000"),
        (43,47,1,"3017/10000"),
        (39,47,1,"37/1000"),
        (53,53,4,"63/1250"),
        (23,55,0,"1849/10000"),
        (45,61,5,"379/2500"),
        (30,63,3,"197/1250"),
        (71,87,0,"2659/10000"),
        (23,95,1,"2867/10000"),
        (38,111,5,"2259/10000"),
        (83,119,6,"869/10000"),
        (51,119,1,"617/2500"),
        (91,127,1,"9541/10000"),
        (54,127,1,"389/10000"),
        (248,255,4,"923/10000"),
        (244,255,4,"11091/10000"),
        (236,255,2,"6819/10000"),
        (230,255,1,"931/10000"),
        (224,255,6,"127/500"),
        (200,255,7,"483/2500"),
        (168,255,5,"481/10000"),
    ))
    verify(9,10,"1/9",(
        (6,15,1,"573/5056"),
        (26,27,3,"835/3792"),
        (24,31,3,"691/5056"),
        (54,63,1,"106967/45504"),
        (78,79,1,"1811/1264"),
        (92,95,6,"21329/11376"),
        (70,95,1,"1811/3792"),
        (30,95,1,"80047/45504"),
    ))
    verify(9,11,"1/12",(
        (3,3,0,"177/10000"),
        (6,7,1,"1479/10000"),
        (30,31,1,"14021/5000"),
        (23,31,4,"4089/5000"),
        (74,75,3,"1327/10000"),
        (91,91,6,"2673/1250"),
        (116,127,4,"2323/10000"),
        (7,223,0,"7439/10000"),
        (54,255,1,"12613/10000"),
        (480,511,5,"1717/5000"),
    ))
