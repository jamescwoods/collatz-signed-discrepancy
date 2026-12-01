"""All-period marking constraints and divergence-safe finite 5x+1 cycle certificate."""
from fractions import Fraction as F
from math import gcd,prod
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(BASE/'round7'),str(BASE/'round9')]
from cf7 import Approximation,intervals,log_interval
from entropy9 import log2_bounds
from effective7 import vandermonde_values, ent_upper, log2up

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

def sparse_costs():
    hmax=F('0.14775')
    ss=F(1,32)
    assert log2_bounds(1+ss+ss**3/(1-ss**4))[1]+5*F('.0282')<F(1,5)
    for colors,A in [(1,F('.0211')),(2,F('.0179'))]:
        t=A/(colors*(1-A))
        cost=log2_bounds(1+colors*t)[1]+A*log2_bounds(1/t)[1]
        assert cost<hmax
        print('sparse colors, alpha, rate upper in millionths',colors,A,divup(cost.numerator*10**6,cost.denominator))
    # Exact binned phase-aware Gibbs bound for countably many excess values.
    Q=1<<30; zsum=F(0); slabs=256
    for j in range(slabs):
        # q/1024 <= 2^(j/256); s=2^(-q/256) <= s_up/2^30.
        qlo,qhi=1024,2048
        while qhi-qlo>1:
            mid=(qlo+qhi)//2
            if mid**slabs<=1024**slabs<<j:qlo=mid
            else:qhi=mid
        q=qlo
        lo,hi=0,Q
        while hi-lo>1:
            s=(lo+hi)//2
            if (s**256<<q)>=Q**256:hi=s
            else:lo=s
        s=F(hi,Q);z=1+s+s**3/(1-s**4)
        zsum+=log2_bounds(z)[1]
    extra=F(1,8*65536) # decreasing left Riemann sum grid correction < log2 Z(0) / m
    h=zsum/slabs+extra+4*F('.0282')
    assert h<hmax
    print('unbounded phase Gibbs Delta, per-site rate upper in millionths',F('.0282'),divup(h.numerator*10**6,h.denominator))
    # Without any published prime or logarithmic-form estimate.
    pure=F('.104')
    for colors,A in [(1,F('.0136')),(2,F('.0117'))]:
        t=A/(colors*(1-A))
        assert log2_bounds(1+colors*t)[1]+A*log2_bounds(1/t)[1]<pure
    assert zsum/slabs+extra+4*F('.0173')<pure
    assert 1+F('21.1488')+F(8192+5,J)<F('22.19')
    pell=(F('22.19')*(J+1)+1)/F('2.32192')+1
    pgap=J-((12*J).bit_length()+11)-pure*pell
    assert pgap>1500
    print('fully elementary α2, α3, Δ and minimum scalar tail bits',.0136,.0117,.0173,pgap.__floor__())
    return hmax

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

def tail_sparsity(h):
    # logfive11 composite certificate.
    j=J;t=F('2.32192');P=F('15.66')
    assert 1+F('14.5902')+F(16791+5,J)<P
    ell=(P*(j+1)+1)/t+1
    cap=8*j
    assert ell+1<cap
    loss=j-(cap.bit_length()+11)-h*ell
    assert loss>600
    print('large-period cost, height exponent and guarded scalar surplus bits',h,P,loss.__floor__())
def tail_width(beta):
    # Round 7 signed Weyl-denominator cells, all assumptions verified again
    # for the prime 5. Only the modular word clock changes; no BLS.
    D=32768;guard=32768; width=4*D;t=F("2.32192");eta=1-F(1,2**20)
    cap=F('15.66');w,_=vandermonde_values(D,13,'signed')
    # Round 7 g2_audit: uniform Fourier cost of an independent order-six G2 block.
    for i in range(6,14): w[i]=min(w[i], w[i-6]*F(12*(D+11),D-6))
    assert (1+guard)*13*width*96*J*2**20<=1<<J
    margins=[]
    for r in range(1,15):
        power=min(cap,F(r+2)); cX=2*r+3 if power<cap else 0
        ell=(power*(J+1)+cX+r+2)/t+1
        assert 12*(ell+1)<96*J
        tb=1+log2up(96*J)
        if r==1:
            hh=F(1);gap=J-tb-beta*(ell+1)
        else:
            var=(1+(1+F(1,guard))*sum(w[1:r]))/4
            hh=ent_upper(var)
            hp=ent_upper(81*var)
            disc=max(0,2*hh-hp)
            # c_m<.322: mean x>=m and max h<=4 imply 2^(k/m)<=5+4/m.
            assert UTH*100000 < 232194*SCALE and F(4,5*2**24)*F(100,69)<F(6,100000)
            freq=(beta-F(322,1000)-F(2,2**24)-(1-eta))/1
            assert freq>0
            fl=prod(1+2**(a+6)*width**(a+1) for a in range(r-1))
            # Pair two already matched lag-one codewords at lag three. The
            # radius is 125:128 since the clock advances 7 bits in 3 steps.
            # Use only when a saving was booked on pairs; positive fourth
            # discount can occur only for ranks with positive pair discount.
            h4=ent_upper(81*253**2*var)
            d4=max(0,2*hp-h4) if disc>0 else 0
            ff=max(0,beta-F(3562,10000)-F(2,2**24)-(1-eta))
            assert beta<F(39,100)
            gap=(r*(J-1-tb)-log2up(fl)-(beta*hh/eta-freq*disc-ff*d4)*ell
                 -freq*disc-4*ff*d4)
        print('width tail (level, rational entropy ceiling, guarded gap floor)',r,hh,gap.__floor__())
        margins.append(gap)
    # At level r=14, even allowing the most optimistic disjoint pair and
    # quadruple counts at beta=1/2, the current budget does not exclude.
    opt=hh/2-F('.1781')*(disc+d4/2)
    assert opt==F(9510803,4000000)>F('2.078')>14*F('2.32193')/F('15.65')
    return min(margins)
def main():
    small_wide(); tiny_sparse(); h=sparse_costs(); small_sparse(h); cf_check()
    tail_sparsity(h); assert tail_width(F('.380'))>5400 and tail_width(F('.381'))>1800
if __name__=='__main__':main()
