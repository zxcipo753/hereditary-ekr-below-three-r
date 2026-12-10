"""Integer and rational checks for the old scalar obstruction and the lex transfer."""
from fractions import Fraction as F
from bisect import bisect_left
from functools import lru_cache
from itertools import combinations
from math import comb


def check(cond,msg):
    if not cond:
        raise RuntimeError(msg)


def mass(j,n,p):
    check(isinstance(j,int) and n>=1 and 0<=j<=2**n and 0<p<1,"word interval")
    if j==2**n:
        return F(1)
    acc=F(0)
    for bit in range(n):
        acc=p+(1-p)*acc if j&(1<<bit) else p*acc
    return acc


def witness(c,g):
    a=c-1
    p=1/a
    v=1-p
    Y=1/(c-2)
    t,s,u=mass(11,5,1-1/c),mass(11,5,1/c),F(11,32)
    f2=max(0,g*(1-(1-g)/v))
    check(g<=1-v*v and t<2*u and max(t,1-t)<p,"depth and capacity")
    check(f2<g*g/2,"triangle-free deletion profile")
    U=a/(p+v*g)
    M=t*(U+p*g+p*p*f2)
    slacks=(Y-M,2*u*(1+Y+s*U)-t-M)
    check(min(slacks)>0,"scalar infeasible")
    return slacks


def row_barrier():
    vhi=F(4,9)
    plo=1-vhi
    deriv=plo+plo**2*(1+1/vhi-2*vhi)-F(9,5)*vhi/(1-vhi**3)**2
    check(deriv>0,"third deletion derivative")
    for c,g in ((F(5,2),F(5,8)),(F(13,5),F(5,8)),(F(27,10),F(5,8)),
                (F(11,4),F(5,8)),(F(441,160),F(5,8))):
        x,y=witness(c,g)
        print("Old scalar budgets at",c,"have slacks greater than",
              (x*10**6).__floor__(),(y*10**6).__floor__(),"millionths.")


def old_upper():
    c=F(1103,400)
    z=1-1/c
    p=1/(c-1)
    v=1-p
    Y=1/(c-2)
    def certified_cost(weight):
        bound=F(0)
        for g in (F(0),F(3,20),F(1,5),F(3,5),F(5,8),F(13,20)):
            den=p+v*g
            offset=weight*(c-1)*(1/den+v*g/den**2)
            slope=p-weight*(c-1)*v/den**2
            mid=(p*p*(1/v-1)-slope)/(2*p*p/v)
            points={F(0),p,F(1),max(p,min(1,mid))}
            bound=max(bound,min(offset+slope*x+p*p*max(0,x*(1-(1-x)/v)) for x in points))
        return bound
    h,hv=certified_cost(F(1)),certified_cost(F(3,10))
    a=c-1
    gcut=F(3,5)
    edge=max(0,gcut*(1-(1-gcut)/v))
    check(1-1/a**2-2/a**3>0,"all limiting component ranks at full weight")
    check(F(3,10)-gcut/a**2-2*edge/a**3>0,"small deletion fraction derivative")
    check(4*F(3,10)*gcut/(p+v*gcut)>hv**2,"large deletion fraction cost")
    Q=(h-hv)*F(10,7)
    T=Y/h
    B=1+Y
    lo=F(2,5)
    check(lo<z*z and 1/c<=(1-1/c)**2,"small scalar exponents")
    U=1/(4*z*z)
    check((1+h)>2*U*max(B+Q*lo**2,B*z+Q*lo**2/z) and 2*U*lo<F(7,10),
          "small scalar range")
    bits=15
    extent=1<<bits
    num,den=z.as_integer_ratio()
    base=den**bits
    sums=[0]
    for mask in range(extent-1,-1,-1):
        check(0<=len(sums)-1<len(sums),"cumulative index")
        ones=bin(mask).count("1")
        sums.append(sums[len(sums)-1]+num**ones*(den-num)**(bits-ones))
    check(len(sums)==extent+1 and sums[extent]==base,"exact product cumulative mass")
    def cap(q,w):
        count=bisect_left(sums,q*base)
        check(0<=count<len(sums) and sums[count]>=q*base,"comparison word")
        if w==F(1,2):
            return F(count,extent)
        check(w==1/c and 0<=extent-count<len(sums),"complementary quantile")
        return 1-F(sums[extent-count],base)
    strips=0
    while lo<T:
        hi=min(T,lo+F(1,4000))
        u=cap(hi,F(1,2))
        # For d>=1/5 power two and convex endpoints suffice.
        D=max(B*F(4,5)+Q*hi**2/F(4,5),B*z+Q*hi**2/z)
        for j in range(100):
            a,b=F(j,500),F(j+1,500)
            ex=(1-a)*cap(hi/(1-b),1/c)
            D=max(D,B*(1-a)+Q*ex)
        check(2*u<F(7,10) and (1+h)*lo>2*u*D,"old optimized scalar window")
        strips+=1
        lo=hi
    print("All depths: old limiting scalar threshold bracket 441/160 to 1103/400;",strips,"upper strips.")


def pivotal_check(n,event,ps):
    ground=1<<n
    for p in ps:
        weights={x:p**bin(x).count("1")*(1-p)**(n-bin(x).count("1")) for x in range(ground)}
        density=sum((weights[x] for x in event),F(0))
        influences=[]
        for j in range(n):
            influences.append(sum((weights[x]/(1-p) for x in range(ground) if not x&(1<<j)
                                   and x not in event and (x|(1<<j)) in event),F(0)))
        maximum=max(influences)
        scale=1+maximum-p*max(0,1-maximum/(1-p))/3
        check(p*(1-p)*scale*sum(influences)>=2*density*(1-density),"pivotal spectrum inequality")


def cube_test():
    n=4
    masks=tuple(range(1<<n))
    def size(x):
        return bin(x).count("1")
    def subset(a,b):
        return a&b==a
    def parents(x):
        return tuple(x^(1<<j) for j in range(n) if x&(1<<j))
    def entire(code):
        return {x for x in masks if code&(1<<x)}
    def powers(items):
        return (frozenset(t) for k in range(len(items)+1) for t in combinations(items,k))
    ps=(F(2,5),F(1,2),F(3,5))
    @lru_cache(None)
    def up(b,sel,p):
        return sum((p**size(x)*(1-p)**(b-size(x)) for x in range(1<<b)
                    if any(subset(a,x) for a in sel)),F(0))
    high_biases=(F(1,2),F(3,5),F(2,3))
    check(len(set(high_biases))==len(high_biases),"pivotal biases")
    pivotal_check(n,set(masks),high_biases)
    hosts=checks=0
    for code in range(1,1<<(1<<n),2):
        D=entire(code)
        if any(any(y not in D for y in parents(x)) for x in D):
            continue
        hosts+=1
        pivotal_check(n,set(masks)-D,high_biases)
        facets={x for x in D if not any(x!=y and subset(x,y) for y in D)}
        b=min(size(x) for x in facets)
        for a in range(b+1):
            level=tuple(x for x in masks if x in D and size(x)==a)
            lex=tuple(sorted((x for x in range(1<<b) if size(x)==a),
                             key=lambda x:tuple(-(x>>j&1) for j in range(b))))
            check(len(set(level))==len(level) and len(set(lex))==len(lex)==comb(b,a),
                  "uniform level")
            for sel in powers(level):
                k=(len(sel)*len(lex)+len(level)-1)//len(level)
                check(0<=k<=len(lex),"virtual lex length")
                virt=frozenset(lex[:k])
                for p in ps:
                    check(up(n,sel,p)>=up(b,virt,p),"hereditary lex transfer")
                    checks+=1
    check(hosts==167 and checks==15456,"four-label enumeration coverage")
    print("Hereditary lex comparison:",hosts,"hosts and",checks,"exact comparisons.")
    print("Pivotal spectrum inequality:",(1+hosts)*len(high_biases),"exact comparisons.")


if __name__=="__main__":
    row_barrier()
    old_upper()
    cube_test()
