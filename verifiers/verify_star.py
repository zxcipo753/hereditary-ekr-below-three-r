"""Exact finite and interval certificates for the weighted hereditary star bound.

Uses only integer arithmetic and fractions. Run without arguments for the
certified coverage. The grid uses outward rounding at every probability bound.
"""
from bisect import bisect_left
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import argparse

GRID = 10**8
ONE = F(1)


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def ceil(x):
    return -((-x.numerator) // x.denominator)


def lower(x):
    return (x.numerator * GRID) // x.denominator


def upper(x):
    return ceil(x * GRID)


def item(xs, j):
    check(isinstance(j, int) and 0 <= j < len(xs), "sequence index out of bounds")
    return xs[j]


def row_cost(A, v, p, p2, sig, weight):
    if not p2:
        return weight*A
    check(A > 0 and 0 <= v <= F(1, 2) and p > 0 and sig >= 1, "local constants")
    kink = 1-1/sig
    best = weight*A
    for a in (F(0), F(1, 5), F(1, 2), F(3, 5), F(2, 3), F(1)):
        den = 1-v*(1-a)
        offset = weight*A*(1/den + v*a/den**2)
        slope = p-weight*A*v/den**2
        mid = (p2*(sig-1)-slope)/(2*p2*sig)
        points = {F(0), kink, ONE, min(ONE, max(kink, mid))}
        best = max(best, min(offset+slope*g+p2*max(0, g*(1-sig*(1-g))) for g in points))
    return best


def row(c0, c1, sl, sh, d, i, weight):
    # c0 <= m/r <= c1, b=m-d, y=(ell-i)/r; use the r-1 switch.
    blo, bhi = c0-d*sh, c1-d*sl
    def bound(yl, yh, target):
        A = (blo-yh-sh)/(yh+sh)
        if weight*A >= target or yl <= sh:
            return weight*A
        D = blo-yh
        v = min(F(1, 2), yl/(yl+sh)*(D-1+sl)/(D-sl))
        p = yl/(bhi-yl+(1-i)*sh)
        p2 = p*(yl-sh)/(bhi-yl+(2-i)*sh)
        sig = yl/(yl-sh)/(1-(1-2*sl)/D)
        return row_cost(A,v,p,p2,sig,weight)
    top = 1-i*sl
    target = F(lower(bound(top,top,F(1000))),GRID)-F(1,20000)
    todo = [(F(0),top,0)]
    while todo:
        a,b,depth = todo.pop()
        val = bound(a,b,target)
        if val >= target:
            continue
        if depth >= 20:
            target = min(target,val)
        else:
            mid=(a+b)/2
            todo.extend(((a,mid,depth+1),(mid,b,depth+1)))
    return F(lower(target),GRID)


def prefix(c,s,d):
    product, total = ONE,F(0)
    for j in range(1,36):
        if j*s >= 1:
            return total
        product *= (1-j*s)/(c-1+(j-d)*s)
        total += product
    return total+product/(c-2)


@lru_cache(maxsize=12000)
def bin_tail(b,k,p):
    # Probability that Bin(b,p) is strictly below k.
    check(0 <= k <= b+1 and 0 < p < 1, "binomial parameters")
    a,z=p.as_integer_ratio()
    return F(sum(comb(b,i)*a**i*(z-a)**(b-i) for i in range(k)),z**b)


@lru_cache(maxsize=100000)
def lex_up(b,a,k,p):
    """Product mass of the upward closure of the first k uniform a-sets."""
    check(0 <= a <= b and 0 <= k <= comb(b,a) and 0<p<1, "slice lex domain")
    if not k:
        return F(0)
    if k==comb(b,a):
        return 1-bin_tail(b,a,p)
    half=comb(b-1,a-1)
    if k<=half:
        return p*lex_up(b-1,a-1,k,p)
    return p*(1-bin_tail(b-1,a-1,p))+(1-p)*lex_up(b-1,a,k-half,p)


@lru_cache(maxsize=24000)
def fair_full(b,a):
    return sum(comb(b,j) for j in range(a,b+1))


@lru_cache(maxsize=100000)
def fair_up(b,a,k):
    check(0<=a<=b and 0<=k<=comb(b,a), "fair slice domain")
    if k==0:
        return 0
    if k==comb(b,a):
        return fair_full(b,a)
    first=comb(b-1,a-1)
    if k<=first:
        return fair_up(b-1,a-1,k)
    return fair_full(b-1,a-1)+fair_up(b-1,a,k-first)


def section_probs(bits, cond):
    # Lower cumulative bounds for an abstract binary law in containing-first order.
    # Rank and bias calls validate each probability before using it.
    cells = [(GRID,0)]
    for j in range(bits):
        nxt = []
        for mass,ones in cells:
            q=cond(j,ones)
            check(0 <= q <= GRID and 0 <= ones <= j, "branch probability")
            yes=(mass*q)//GRID
            # The rounded conditional law is lexicographically dominated by the true law.
            nxt.extend(((yes,ones+1),(mass-yes,ones)))
        cells=nxt
    acc=0
    out=[0]
    for mass,_ in cells:
        acc+=mass
        out.append(acc)
    check(acc==GRID and len(out)==2**bits+1, "word census")
    return tuple(out)


@lru_cache(maxsize=256)
def product_cdf(bits,p):
    q=lower(p)
    return section_probs(bits,lambda j,k:q)


def bern_lower(count,bits,p):
    return item(product_cdf(bits,p),count)


def bern_upper(count,bits,p):
    return GRID-bern_lower(2**bits-count,bits,1-p)


def one_sided_exp(x):
    check(x >= 0, "negative concentration exponent")
    if x>=40:
        return F(1,2**40)
    term,total=ONE,ONE
    for k in range(1,32):
        term*=x/k
        total+=term
    return 1/total


@lru_cache(maxsize=1024)
def mode_bound(k,rest):
    # Relative masses of neighbours of the mode at bias k/(k+rest).
    check(k>0 and rest>0, "mode away from endpoints")
    total=GRID
    for a,b in ((k,rest),(rest,k)):
        term=GRID
        for i in range(1,min(b,140)+1):
            term=term*a*(b-i+1)//((a+i)*b)
            total+=term
    return F(GRID,total)


class Profile:
    def __init__(self,first,last,coeff,d,bits):
        self.bits=bits
        self.first=first
        self.last=last
        self.a=first-1
        self.b=ceil(coeff*first)-d
        self.minrest=self.b-(first-2)
        self.small=(first==last and first<=29)
        if self.small:
            self.size=comb(self.b,self.a)
            return
        check(first-1>=bits and self.b-self.a>=bits, "too few slice labels")
        sl=F(0) if last is None else F(1,last)
        sh=F(1,first)
        c0=F(ceil(coeff*first),first) if first==last else coeff
        def conditional(j,k):
            # b=m-d, high slice has b-(r-1) ones. j-k revealed zeros.
            def value(s):
                return 1-(1-(1+j-k)*s)/(c0-(d+j)*s)
            return lower(min(value(sl),value(sh)))
        self.cdf=section_probs(bits,conditional)
        self.rho=max((1-s)/(c0-d*s) for s in (sl,sh))
        self.size=2**bits

    @lru_cache(maxsize=2048)
    def tail(self,p):
        if self.b<=450 and self.first==self.last:
            return upper(bin_tail(self.b,self.a,p))
        delta=p-self.rho
        if delta<=0:
            return GRID
        extra=min(ONE,mode_bound(self.first-2,self.minrest)*p*(1-self.rho)/delta)
        return upper(extra*one_sided_exp(2*self.b*delta**2))

    @lru_cache(maxsize=32000)
    def count(self,t):
        check(0<=t<=GRID,"missing density")
        if self.small:
            return self.size-ceil(F(GRID-t,GRID)*self.size)
        j=bisect_left(self.cdf,t)
        check(item(self.cdf,j)>=t,"uncovered slice quantile")
        return j

    @lru_cache(maxsize=32000)
    def hit(self,t,p):
        if self.small:
            red=ceil(F(GRID-t,GRID)*self.size)
            if p==F(1,2):
                return GRID-fair_up(self.b,self.a,red)*GRID//(1<<self.b)
            return upper(1-lex_up(self.b,self.a,red,1-p))
        return min(GRID,bern_upper(self.count(t),self.bits,p)+(self.tail(1-p)*(GRID-t)+GRID-1)//GRID)

    @lru_cache(maxsize=32000)
    def blue(self,t):
        fair=F(1,2)
        cap=self.hit(t,fair)
        if self.small:
            lo,hi=0,self.size+1
            while hi-lo>1:
                mid=(lo+hi)//2
                if fair_up(self.b,self.a,mid)*GRID//(1<<self.b)>cap:
                    hi=mid
                else:
                    lo=mid
            return (lo*GRID+self.size-1)//self.size
        # If selected density exceeds the low-slice mass of C_j,
        # its fair upward mass is at least j/2^bits minus the small binomial tail.
        j=min(self.size,1+(cap+self.tail(fair))*self.size//GRID)
        return GRID-item(self.cdf,self.size-j)


def positive_pow2_sbound(t,cap):
    check(0<=t<=GRID and 0<cap<=GRID,"exclusive capacity")
    return (t*t+cap-1)//cap


def base_constants(first,last,coeff):
    sl=F(0) if last is None else F(1,last)
    sh=F(1,first)
    c0=F(ceil(coeff*first),first) if last==first else coeff
    c1=c0 if last==first else coeff+sh
    Y=prefix(c0,sl,0)
    initial=row(c0,c1,sl,sh,0,0,ONE)
    T=Y/initial
    check(initial>0,"initial row")
    # Initial vertex density credit for every component rank. Used separately
    # for rank five; larger blocks may discard it.
    dic={}
    for depth in (1,2):
        full=min(row(c0,c1,sl,sh,depth,i,ONE) for i in (0,1))
        dic[depth]=(full,1+prefix(c0,sl,depth),
                    row(c0,c1,sl,sh,depth,1,F(1,4)))
    dmax=max((1-s)/(c0-s) for s in (sl,sh))
    rho=max((1-s)/(c0-2*s) for s in (sl,sh))
    return upper(T),dic,upper(dmax),upper(rho)


def cap_rows(hi,dmax,rho,profile,step):
    D=[]
    for d0 in range(0,dmax,step):
        d1=min(dmax,d0+step)
        c0,c1=GRID-d0,GRID-d1
        missing=min(GRID,(hi*GRID+c1-1)//c1)
        smax=min(hi,(c0*profile.blue(missing)+GRID-1)//GRID,
                 (c0*rho+GRID-1)//GRID, positive_pow2_sbound(hi,c1))
        D.append((c0,c1,smax,missing))
    return D


def fair_factor(constants, rows, ulim):
    h,B,hv=constants
    Q=max(F(0),(h-hv)*4/3) if ulim<=3*GRID//8 else h
    denom=max(B*c0+Q*s for c0,c1,s,missing in rows)
    return (1+h)*GRID/(2*denom)


def required_missing(profile, observed):
    if observed<=0:
        return 0
    if profile.small:
        lo,hi=0,GRID
        if profile.hit(0,F(1,2))>=observed:
            return 0
        while hi-lo>1:
            mid=(lo+hi)//2
            if profile.hit(mid,F(1,2))>=observed:
                hi=mid
            else:
                lo=mid
        return lo
    j=max(0,(observed-profile.tail(F(1,2))-2)*profile.size//GRID)
    return item(profile.cdf,j) if j else 0


def small_div(first,last,c,constants,dmax,rho,cut):
    if first<27:
        return False
    z=1-F(dmax,GRID)
    check(F(rho,GRID)<=(1-F(rho,GRID))**2, "cross exponent two")
    if F(cut,GRID)>z*z:
        return False
    b=ceil(c*first)-1
    k=2*(c-F(1,first))*(z-F(1,2))**2
    check(k*first>=1,"small-diversity concentration monotonicity")
    # Retain the true decreasing r exp(-k r); scale r by comparing at first.
    tailterm=first/z*one_sided_exp(k*first)
    if last==first and b<=450:
        tailterm=first/z*bin_tail(b,first-1,F(1,2))
    E=(1+F(1,b))/(4*z*z)+tailterm
    h,B,hv=constants
    Q=max(F(0),(h-hv)*4/3)
    t=F(cut,GRID)
    D=max(B+Q*t*t,B*z+Q*t*t/z)
    return 2*t*E<=F(3,4) and 2*E*D<1+h


def certify(first,last,c,bits=12,ode=True):
    check(isinstance(first,int) and first>=3 and (last is None or
          isinstance(last,int) and last>=first), "rank block")
    check(F(5,2)<=c<=F(14,5) and 1<=bits<=18,"coefficient or cylinder depth")
    T,cs,dmax,rho=base_constants(first,last,c)
    h1=cs[1]
    half=F(1,2)
    P=Profile(first,last,c,1,bits)
    E=Profile(first,last,c,2,bits)
    cut=GRID*36//100
    if small_div(first,last,c,h1,dmax,rho,cut):
        bottom=min(cut,T)
    else:
        check(last is not None,"unbounded small-diversity interval")
        # alpha >= 2 implies t >= z/r.
        check(F(rho,GRID)<=(1-F(rho,GRID))**2,"rank range for diversity")
        bottom=(GRID-dmax)//last
    if bottom>=T:
        return True
    def strip(lo,hi,precision):
        U=P.hit(hi,half)
        step=GRID//(500 if precision==2 else 200 if precision==1 else 80)
        rows=cap_rows(hi,dmax,rho,E,step)
        K=fair_factor(cs[1],rows,U)
        L=int(K*lo)
        if L>U:
            return True
        if not ode or precision==0:
            return False
        # Fair restrictions after deletion of each second coordinate.
        for _ in range(2):
            K2=fair_factor(cs[2],rows,U)
            tightened=[]
            for c0,c1,s,missing in rows:
                lower0=int(K2*max(0,lo-s))
                redloss=required_missing(E,lower0)
                missing=min(missing,(hi*GRID-(GRID-c0)*redloss+c1-1)//c1)
                s=min(s,(c0*E.blue(missing)+GRID-1)//GRID)
                tightened.append((c0,c1,s,missing))
            rows=tightened
        L=int(fair_factor(cs[1],rows,U)*lo)
        if L>U:
            return True
        K2=fair_factor(cs[2],rows,U)
        sections=set()
        for c0,c1,s,missing in rows:
            lower0=int(K2*max(0,lo-s))
            j=lower0*2**bits//GRID
            sections.add((j,missing))
        # At the left endpoint and after every step, EKL raises the
        # continuing lower bound to the best certified lexicographic cylinder.
        cylinder=L*2**bits//GRID
        scale=800 if precision==2 else 400
        last_bias=508 if precision==2 else 253
        for n in range(scale//2,last_bias):
            w,wp=F(n,scale),F(n+1,scale)
            um=P.hit(hi,wp)
            if um>=GRID*95//100:
                break
            L=max(L,bern_lower(cylinder,bits,w))
            if L>um:
                return True
            I=0
            for j,missing in sections:
                absent=bern_lower(j,bits,w)
                present=E.hit(missing,wp)
                I=max(I,min(ceil(F(um-absent)/w),ceil(F(present-L)/(1-wp))))
            I=min(GRID,max(0,I))
            fmin=min(L*(GRID-L),um*(GRID-um))
            # Pivotal-event Fourier mass forced above degree one by a
            # negative-correlation coupling. Use the whole bias interval.
            penalty=w*max(F(0),GRID-I/(1-wp))/3
            growth=2*fmin/(GRID+I-penalty)/(w*(1-w))*(wp-w)
            L+=growth.numerator//growth.denominator
            if L>um:
                return True
            # Upper-rounded product cdf inverted by complement.
            counts=product_cdf(bits,1-wp)
            j=2**bits-bisect_left(counts,GRID-L)
            check(0<=j<=2**bits and bern_upper(j,bits,wp)<=L,"inverse lex lower")
            cylinder=max(cylinder,j)
        return False
    pending=[(bottom,T)]
    while pending:
        lo,hi=pending.pop()
        if strip(lo,hi,0):
            continue
        if hi-lo<=GRID//300 and strip(lo,hi,1):
            continue
        if hi-lo<=GRID//1000 and strip(lo,hi,2):
            continue
        if hi-lo<=GRID//12000:
            return (lo,hi)
        mid=(lo+hi)//2
        pending.extend(((mid,hi),(lo,mid)))
    return True


def run_all(c):
    ends=(47,63,79,99,149,219,349,449,599,799,999,1299,1599,1999,2599,
          3399,4999,7999,14999)
    check(len(set(ends))==len(ends) and tuple(sorted(ends))==ends,"rank cuts")
    check(F(5,2)<=c<=F(14,5),"supported theorem coefficient")
    inherited_ranks=[]
    passed=[]
    for r in range(1,48):
        if r<=2:
            inherited_ranks.append(r)
        else:
            ans=certify(r,r,c)
            check(ans is True,"rank %s failed %s"%(r,ans))
            passed.append((r,r))
    start=48
    for end in ends:
        if end<start:
            continue
        check(start<=end,"empty block")
        pending=[(start,end)]
        while pending:
            a,b=pending.pop()
            ans=certify(a,b,c)
            if ans is True:
                passed.append((a,b))
            else:
                check(a<b,"singleton %s failed at %s"%(a,ans))
                mid=(a+b)//2
                pending.extend(((a,mid),(mid+1,b)))
        start=end+1
    check(certify(start,None,c) is True,"infinite block failed")
    pieces=sorted(passed+[(r,r) for r in inherited_ranks])
    check(len(set(pieces))==len(pieces),"duplicate rank blocks")
    next_rank=1
    for a,b in pieces:
        check(a==next_rank and a<=b,"rank coverage gap or overlap")
        next_rank=b+1
    check(next_rank==start,"finite rank coverage")
    inherited=len(inherited_ranks)
    print("Weighted star coefficient %s, %d finite blocks, %d elementary base ranks, infinite block from %d."
          %(c,len(passed),inherited,start))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--block",nargs=2,type=int)
    ap.add_argument("--coefficient",default="549/200")
    args=ap.parse_args()
    c=F(args.coefficient)
    if args.block:
        first,last=args.block
        answer=certify(first,last or None,c)
        check(answer is True,"block failed at %s"%(answer,))
        print("Certified",first,last or "infinity",c)
    else:
        run_all(c)
