"""All-period marking constraints and divergence-safe finite 5x+1 cycle certificate."""
from fractions import Fraction as F
from math import gcd,prod
from cf7 import Approximation,intervals,log_interval

J=262144
SCALE=1<<320
def divup(x,y):return -(-x//y)
class Approx5(Approximation):
    def __init__(self,bits):
        self.y0,self.y1=log_interval(3,bits)
        l,u=log_interval(9,bits)
        self.x0=2*self.y0+l;self.x1=2*self.y1+u
        self.n,self.d=self.x0+self.x1,self.y0+self.y1
        self.p,self.oldp,self.q,self.oldq=1,0,0,1
    def encl(self):
        return self.x0*SCALE//self.y1,divup(self.x1*SCALE,self.y0)
LTH,UTH=Approx5(336).encl()
assert F(LTH,SCALE)>F('2.32192') and F(UTH,SCALE)<F('2.32193')
assert 2*(F(1,3)+F(1,81))>F('.69')
def length5(z):
    """Smallest ell with 5**ell > integer z."""
    lo=-1; hi=max(0,(z.bit_length()+1)//2)
    while hi-lo>1:
        mid=(hi+lo)//2
        if 5**mid>z:hi=mid
        else:lo=mid
    return hi

def forsmallbands():
    a=Approx5(336)
    p,q=1,0; prev=0,1
    n,d=a.x0+a.x1,a.y0+a.y1
    convergents=[]
    while d:
        v,r=divmod(n,d); n,d=d,r
        p,q,prev=v*p+prev[0],v*q+prev[1],(p,q)
        if q.bit_length()>135:break
        if p:convergents.append((p,q))
    yield from convergents
def finite_candidates(j,cs):
    # If the single factor count fails to eliminate M>=2^j, its height cap
    # is >=5^ell whenever (ell+1)*2^ell<2^j.
    base=1<<j;hi=2*base
    p,q=max(((p,q) for p,q in cs if q<=hi),key=lambda row:row[1])
    ell=0
    while (ell+2)*(1<<(ell+1))<base:ell+=1
    gapup=divup(2*hi*SCALE,5**ell)
    residual=max(abs(q*LTH-p*SCALE),abs(q*UTH-p*SCALE))
    tmin=-(hi*residual//SCALE+1); tmax=(q*gapup+hi*residual)//SCALE+1
    for t in range(tmin,tmax+1):
        m=base+((-t*pow(p,-1,q)-base)%q if q>1 else 0)
        while m<hi:
            k=(t+p*m)//q;gap=k*SCALE-m*UTH
            assert gap>0 or k*SCALE<=m*LTH
            if gcd(k,m)==1 and gap>0 and k<3*m:
                cap=divup(400*m*SCALE,345*gap)
                l=length5(cap)
                if cap>=m and (l+1)*(1<<l)>=m:yield m,k,cap
            m+=q
def factor_cells(m,k,cap):
    # uniform/no eligibility cuts for arbitrary binary masks, including span=2
    for ell in range(1,length5(cap)+1):
        cuts=sorted({0,m}|{(-t*k)%m for t in range(ell+1)})
        R=5**ell
        for a,z in zip(cuts,cuts[1:]):
            n=z-a
            diam=(3*m*m+7*cap*(n-1))//(10*m)
            if n>(1<<ell)*(1+diam//R):return True
    return False
def legal_zeros(m,k,cap):
    # Reverse clock fixed at terminal reduced rank zero. L past additive
    # symbols 1 or 2 enumerate a superset of every possible integer x0.
    ell=length5(cap); mod=5**ell
    residue={0}; shift=1
    for t in range(ell):
        rank=((ell-t)*k)%m
        nextrank=(rank-k)%m; d=(k+nextrank-rank)//m
        add=(1,) if rank==0 else (1,2)
        residue={(5*x+c*shift)%mod for x in residue for c in add}
        shift=(shift*(1<<d))%mod
    inv=pow(shift,-1,mod)
    for u in residue:
        n=(u*inv)%mod
        if n and n<=cap and n&1:yield n
def stepped(x):
    v=5*x+1; d=(v&-v).bit_length()-1
    return v>>d,d
def verify_word(m,k,n):
    x=n;H=0;minx=x
    for i in range(1,m+1):
        x,d=stepped(x);H+=m*d-k
        if H<0 or H>2*m:return None
        if x==n and i<m:return None
        minx=min(minx,x)
    if x==n and H==0:return minx
    return None

def small_wide():
    cs=list(forsmallbands()); rowcount=0;hard=0;starts=0;sol=set();maxhard=0
    for j in range(1,128):
        for m,k,c in finite_candidates(j,cs):
            rowcount+=1
            if factor_cells(m,k,c):continue
            hard+=1;maxhard=max(maxhard,m)
            for x in legal_zeros(m,k,c):
                starts+=1
                y=verify_word(m,k,x)
                if y is not None:sol.add((m,k,y))
    assert sol=={(2,5,1),(3,7,17)}
    print('small binary determinant candidates, cell survivors, rank-zero starts, largest surviving m',rowcount,hard,starts,maxhard)
    print('cycles (m,k,odd minimum) with span<=2 for m<2^128',sorted(sol))

def word_data(x,w):
    m=len(w);k=sum(w);g=gcd(m,k)
    cum=0;h=[]
    for i,d in enumerate(w):
        h.append(m*cum-i*k);cum+=d
    out=[v-min(h) for v in h];es=[v//m for v in out]
    alpha=F(sum(v>0 for v in es),m)
    return m//g,F(max(out),m),alpha,F(sum((1<<v)-1 for v in es),m)

def tiny_sparse():
    # If span<3 or Delta<=.028 then mean(h)<8. For arbitrary span/g under
    # that assumption M<=8m/(5Lambda), and every positive x<=M*mean(x).
    largest=0;Mmax=0
    for m in range(1,128):
        p=5**m;k=p.bit_length()
        upper=(m<<k)//(5*((1<<k)-p))
        largest=max(largest,upper)
        gap=k*SCALE-m*UTH
        assert gap>0
        Mmax=max(Mmax,800*m*SCALE//(345*gap))
    cycles=[]
    for n in range(1,largest+1,2):
        x=n;w=[]
        for i in range(1,Mmax+1):
            x,d=stepped(x);w.append(d)
            if x<n or x>Mmax**2:break
            if x==n:
                mred,span,alpha,deltalb=word_data(n,w)
                if mred<128:cycles.append((n,len(w),span,alpha,deltalb))
                break
    assert {r[0] for r in cycles}=={1,13,17}
    assert all(a>F('.03') and delta>F('.03') for _,_,s,a,delta in cycles)
    print('arbitrary-gcd bounded-mean tiny search minimum cap, period cap, maximum-state cap',largest,Mmax,Mmax**2)
    print('tiny reduced m<128 actual cycles (min, period, span, positive excess fraction, unweighted excess)',cycles)

def small_sparse(h):
    # Only log-factor/orbit mean needed. k>=ceil(m theta). All natural
    # m and k, including repeated reduced laps, are covered.
    bad=[]
    for m in range(128,1<<18):
        k=m*LTH//SCALE+1
        assert m*UTH<k*SCALE
        gap=k*SCALE-m*UTH
        cap=800*m*SCALE//(345*gap)
        ell=length5(cap)
        # integer rounding test 2^(ell*h)*(ell+1)*4 < m with coarser h=3/20
        if (4*(ell+1))**5<<ell>=m**5:bad.append(m)
    assert not bad
    print('sparse/mean factor individual reduced denominators', (1<<18)-128)
def cf_check():
    approx=Approx5(2*J+160)
    # Forward first powers are small. Bounds after each band verify
    # 2·2^u |Q theta-P|<1 explicitly at both endpoints.
    prev=18; bands=0;binary=0; mingap=10**100; mins=10**100
    for j,u in list(intervals(18,128,10))+list(intervals(128,J,32)):
        assert j==prev;prev=u
        p,q=approx.solve(u)
        height=q<<(u+3) # > max(8/(5 ln 2) * 2*2^u*q,4/(5 ln 2) * 2*2^u*q)
        ell=length5(height);N=ell+1
        # no legal factor allocation; sparse capped by .15 per position
        assert (4*N)**5 << ell < (1<<(5*j))
        mins=min(mins,j-(4*N).bit_length()-divup(ell,5))
        if j>=128:
            assert N<<ell < 1<<j
            mingap=min(mingap,j-N.bit_length()-ell)
            binary+=1
        bands+=1
    assert prev==J
    print('CF bands through 2^262144, wide binary bands, minimum guarded bits binary & sparse',bands,binary,mingap,mins)

