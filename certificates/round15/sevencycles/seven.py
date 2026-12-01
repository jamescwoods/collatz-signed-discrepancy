"""Exact bounded-period certificates for positive 7x+1. Standard Python only."""
from fractions import Fraction as F
from math import gcd
from cf_base import Approximation,log_interval,intervals
S=1<<330
def ceildiv(x,y):return -(-x//y)
class Approx7(Approximation):
    def __init__(self,bits):
        self.y0,self.y1=log_interval(3,bits)
        a,b=log_interval(15,bits)
        self.x0,self.x1=3*self.y0-b,3*self.y1-a
        self.n,self.d=self.x0+self.x1,self.y0+self.y1
        self.p,self.oldp,self.q,self.oldq=1,0,0,1
ap=Approx7(350);lo,hi=ap.x0*S//ap.y1,ceildiv(ap.x1*S,ap.y0)
assert F('2.8073549')<F(lo,S)<F(hi,S)<F('2.8073550')
def length(n):
    i=0;q=1
    while q<=n:i+=1;q*=7
    return i
def cs():
    p,q,p0,q0=1,0,0,1;n,d=lo+hi,2*S
    while d:
        v,r=divmod(n,d);n,d=d,r;p,q,p0,q0=v*p+p0,v*q+q0,p,q
        if q.bit_length()>135:break
        yield p,q
def candidates(j,cvs):
    s=1<<j;u=2*s;p,q=max(((p,q) for p,q in cvs if q<=u),key=lambda row:row[1])
    ell=0
    while (ell+2)<<(ell+1)<s:ell+=1
    gapup=ceildiv(u*S,7**ell)
    resid=max(abs(q*lo-p*S),abs(q*hi-p*S))
    for t in range(-(u*resid//S+1),(q*gapup+u*resid)//S+2):
        m=s+((-t*pow(p,-1,q)-s)%q if q>1 else 0)
        while m<u:
            k=(t+p*m)//q;gap=k*S-m*hi
            assert gap>0 or k*S<=m*lo
            if gap>0 and k<3*m and gcd(k,m)==1:
                cap=m*S//gap
                if cap>=m and (length(cap)+1)<<length(cap)>=m:yield m,k,cap
            m+=q
def cells(m,k,cap):
    for ell in range(1,length(cap)+1):
        cuts=sorted({0,m}|{(-t*k)%m for t in range(ell+1)})
        for a,z in zip(cuts,cuts[1:]):
            v=z-a
            diam=3*m//14+ceildiv(7*cap*(v-1),10*m)
            if v>(1<<ell)*(1+diam//7**ell):return True
    return False
def step(x):
    v=7*x+1;d=(v&-v).bit_length()-1;return v>>d,d
def root_starts(m,k,cap):
    ell=length(cap);mod=7**ell;res={0};shift=1
    for t in range(ell):
        i=((ell-t)*k)%m; d=(k+(i-k)%m-i)//m
        vals=(1,) if i==0 else (1,2)
        res={(7*x+c*shift)%mod for x in res for c in vals};shift=(shift<<d)%mod
    inv=pow(shift,-1,mod)
    for value in res:
        x=(value*inv)%mod
        if 0<x<=cap and x&1: yield x
def finite():
    rows=surv=starts=largest=0
    cvs=list(cs());sol=[]
    for j in range(1,128):
        for m,k,cap in candidates(j,cvs):
            rows+=1
            if cells(m,k,cap):continue
            surv+=1;largest=max(largest,m)
            for z in root_starts(m,k,cap):
                starts+=1;x=z;H=0
                for i in range(1,m+1):
                    x,d=step(x);H+=m*d-k
                    if H<0 or H>2*m or x>cap: break
                    if x==z:
                        if i==m and H==0:sol.append((z,m,k))
                        break
    assert sol==[]
    print('2 <= m < 2^128, span <= 2: baseline candidates, phase survivors, starts, maximum surviving period',rows,surv,starts,largest,flush=True)
def small_high():
    cap=Mmax=0
    for m in range(1,128):
        v=7**m;A=1<<v.bit_length();u=m*A//(7*(A-v));cap=max(cap,u);Mmax=max(Mmax,(16*m*A)//(7*(A-v)))
    found=[]
    for z in range(1,cap+1,2):
        x=z
        for i in range(1,Mmax+1):
            x,d=step(x)
            if x<z or x>Mmax**2:break
            if x==z:
                found.append((z,i));break
    assert found==[(1,1)]
    print('m < 128, mean h <=16: minimum, period, maximum caps; all returns',cap,Mmax,Mmax**2,found,flush=True)
def bridges(jmax):
    # A coarse factor/Markov bound threshold of 1/5 bits per exposure for sparse mean etc.
    for m in range(128,1<<18):
        k=(m*lo)//S+1;gap=k*S-m*hi;assert gap>0
        # mean(h)<=16 or span<4 gives all x<=16*m/(7*Lambda) or Markov x<=2*mean
        cap=7*m*S//gap;ell=length(cap)
        assert (2*(ell+1))**5*(1<<(ell+1))<m**5
        # This spends one bit on the endpoint quotient entropy, as in sparse7.md.
    cv=Approx7(2*jmax+160);ct=0;lowbits=10**8
    for j,u in list(intervals(18,128,9))+list(intervals(128,jmax,12)):
        p,q=cv.solve(u);cap=(q<<u)*14;ell=length(cap)
        assert (2*(ell+1))**5*(1<<(ell+1))<(1<<j)**5
        if j>=128:
            assert (ell+1)<<ell < 1<<j
            lowbits=min(lowbits,j-(ell+1).bit_length()-ell)
        ct+=1
    print('intermediate/large exact sqrt-free CF certificate: checked up to log2(m) =',jmax,'with',ct,'bands, minimum width-two guarded surplus',lowbits,flush=True)

def controls():
    from itertools import combinations
    found={}
    for M in range(2,10):
        for K in range((7**M).bit_length(),(7**M).bit_length()+8):
            for cuts in combinations(range(1,K),M-1):
                ks=(0,)+cuts;w=tuple(b-a for a,b in zip(ks,ks[1:]+(K,)))
                if min(w[i:]+w[:i] for i in range(M))!=w or any(w==w[:i]*(M//i) for i in range(1,M) if M%i==0):continue
                H=[M*t-j*K for j,t in enumerate(ks)];s=F(max(H)-min(H),M);g=gcd(M,K)
                if not (3<s<4 or s>=4 or g>1):continue
                v=F(sum(7**(M-j-1)*(1<<ks[j]) for j in range(M)),(1<<K)-7**M)
                if g<2:continue
                m=M//g;k=K//g;b=v.denominator
                unit=7**m*pow(2**k,-1,b)%b
                ordv=1;v0=unit
                while v0!=1 and ordv<g*3:v0=v0*unit%b;ordv+=1
                cat='inside' if 3<s<4 else ('outside' if s>=4 else 'low')
                if cat=='outside' and ordv==g:continue
                if cat not in found:
                    y=v
                    for a in w:
                        h=7*y+1;assert (abs(h.numerator)&-abs(h.numerator))==1<<a;y=h/(1<<a)
                    assert y==v
                    if s<4:assert ordv==g
                    found[cat]=(v,w,s,g,ordv)
                if len(found)==3:print('genuine rational controls',found,flush=True);return
    print(found)
if __name__=='__main__':
    import sys
    if '--controls' in sys.argv: controls()
    else:
        finite();small_high();bridges(int(sys.argv[1]) if len(sys.argv)>1 else 1024)
