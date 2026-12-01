"""Rational extrema, endpoint clearing and effective homogeneous logarithmic forms."""
from fractions import Fraction as F
from functools import reduce,lru_cache
from math import comb,gcd,lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'round9'))
from entropy9 import log2_bounds
from symmetric_audit9 import multiply,at,rem,derivative,variation
# Coefficients are stored in increasing powers of t=(x-35)^2.
P=[[-49,1],[-25,1],[0,1],[-35,3],[-735,71],[-1225,121],[-1225,113],
   [25725,-3066,61],[-245,29],[2695,-334,7]]
DEN=10**8
NUM=[49888188,49964970,49723540,31348,15284,45390,156172,34943,101452,1885]
W=[F(a,DEN) for a in NUM]
primes=(2,3,5,7); scales=(3,1,1,1); req=(4,1,2,2)
R=F('25.212')
LOG2E=F('1.442695041')
LOGLN2=F('.69314718055')
ULOG2=F('.69314718057')
# Fixed directed bounds in bits. All numerical decisions use rational enclosures.
def vp(n,p):
    if n==0:return 100000
    a=0
    while n%p==0:a+=1;n//=p
    return a

def as_x(poly):
    total=[0]*(2*len(poly)-1)
    term=[1]
    for c in poly:
        for j,v in enumerate(term):total[j]+=c*v
        term=multiply(term,[1225,-70,1])
    return total
CONT=[[min(vp(c,pr)+scale*i for i,c in enumerate(as_x(poly))) for poly in P]
      for pr,scale in zip(primes,scales)]

def bounds(poly,l,u):
    vals=[at(poly,l),at(poly,u)]
    if len(poly)==3:
        x=F(-poly[1],2*poly[2])
        if l<x<u:vals.append(at(poly,x))
    lo,hi=min(vals),max(vals)
    return (0 if lo<=0<=hi else min(abs(lo),abs(hi))),max(abs(lo),abs(hi))

def contents(v):
    return [max(0,need-sum(w*y for w,y in zip(v,c))) for c,need in zip(CONT,req)]

def dot_log(v,values):
    v=list(v);values=list(values)
    assert min(v)>=0 and min(values)>0
    # Round the individual logs on a rational mesh before adding them.
    up=lambda x:F((x*10**13).__ceil__(),10**13)
    return tuple(sum(w*(up(z[s]) if s else -up(-z[s])) for w,z in zip(v,[log2_bounds(F(z)) for z in values])) for s in (0,1))

def primitive(p):
    q=reduce(lcm,[F(x).denominator for x in p],1)
    b=[int(x*q) for x in p];g=reduce(gcd,b,0)
    return [v//g for v in b] if g else []
def add_scaled(p,q,v):
    if len(p)<len(q):p.extend([0]*(len(q)-len(p)))
    for i,c in enumerate(q):p[i]+=c*v
def stationary(weights,N):
    # numerator of sum e_i(1225-t)P_i'/P_i+N
    whole=reduce(multiply,P,[1]);a=[N*z for z in whole]
    for i,w in enumerate(weights):
        b=reduce(multiply,[p for j,p in enumerate(P)if j!=i],[1])
        add_scaled(a,multiply(multiply(b,derivative(P[i])),[1225,-1]),w)
    return primitive(a)
def sturm(p):
    s=[p,primitive(derivative(p))]
    while True:
        x=rem(s[-2],s[-1])
        if not x:break
        s.append(primitive([-u for u in x]))
    return s
def variations(s,x):
    return variation([1 if v>0 else -1 for p in s if (v:=at(p,x))])
def logprofile(l,u):
    bb=[bounds(p,l,u) for p in P]
    return dot_log(W,[a for a,b in bb])[0]-log2_bounds(1225-l)[1],dot_log(W,[b for a,b in bb])[1]-log2_bounds(1225-u)[0]
def powerlist(n):
    # First two factors odd give opposite signs on the two integration intervals.
    return [v+(v%2!=int(i<2)) for i,w in enumerate(W) for v in [(w*n).__ceil__()]]
def exttest():
    ec=(8386801,9950024,10262345,10298325,10424126,10683470,11252631,11728947,37426139,38880844,39676226)
    p=stationary(NUM,DEN);s=sturm(p)
    count=variations(s,0)-variations(s,49);assert count==len(ec)
    peaks=[]
    for v in ec:
        l,u=F(v-4,10**6),F(v+4,10**6)
        assert variations(s,l)-variations(s,u)==1
        for _ in range(28):
            a=(l+u)/2
            if at(p,l)*at(p,a)<=0:u=a
            else:l=a
        X,Y=logprofile(l,u);peaks.append(Y)
    # Roots of the numerator factors for the Cauchy radius proof and interlacing.
    Q=reduce(multiply,P,[1]); ss=sturm(Q)
    assert at(Q,0)==0==at(Q,49) and at(Q,-1)!=0 and at(Q,50)!=0
    assert variations(ss,-1)-variations(ss,50)==len(Q)-1
    assert all( (len(pp)==2 and 0<=-F(pp[0],pp[1])<=49) or
                (len(pp)==3 and pp[0]>0 and pp[1]<0 and at(pp,49)>0 and
                 0<-F(pp[1],2*pp[2])<49 and pp[1]**2>4*pp[2]*pp[0]) for pp in P )
    assert R*R<70*28 and 48*DEN==4*sum(len(poly)-1 for poly in P)*DEN
    assert max(peaks)<F('-3.98332555')
    # Fixed subinterval in t also used for the zero-integer case.
    lo,hi=F('9.950023'),F('9.950025')
    low,_=logprofile(lo,hi)
    assert low>F('-3.9833270')
    errlo=dot_log([F(2)]*len(P),[min(1,bounds(p,lo,hi)[0]) for p in P])[0]
    errhi=dot_log([F(2)]*len(P),[max(1,bounds(p,F(0),F(49))[1]) for p in P])[1]
    assert errhi<190 and errlo>-2 and (hi-lo)*2**36>4*14*1225
    for n in (1,3,5):
        pp=stationary(powerlist(n),n+1);ss=sturm(pp)
        assert variations(ss,0)-variations(ss,49)==len(ec)
    print('11 stationary points, in increasing t, upper log2 heights in millionths:',[int((p*10**6).__ceil__()) for p in peaks])
    print('rounding factors, integral upper / lower bits',errhi.__ceil__(),(-errlo).__ceil__())
def parameters():
    assert sum(w*(len(p)-1)for p,w in zip(P,W))==F(3,2)
    q=F(1,3);v=sum(2*q**(2*i+1)/(2*i+1) for i in range(20))
    assert LOGLN2<v<v+2*q**41/(41*(1-q*q))<ULOG2
    assert LOG2E*LOGLN2>1
    cup=dot_log(contents(W),primes)[1]
    up=dot_log(W,[at(p,(35+R)**2) for p in P])[1]-log2_bounds(R*(70+R))[0]
    # Additional exponents each lie in [0,2), at all sample sizes.
    qup=dot_log([F(2)]*len(P),[max(1,at(p,(35+R)**2)) for p in P])[1]
    print('base rates log2 (clear, a1) and a1 rounding bits:',
        (cup*10**9).__ceil__(),(up*10**9).__ceil__(),qup.__ceil__())
    return cup,up,qup
def form(delta,A,mu,params=None):
    """Assumes psi(z)<=(1+delta) z + A, z>=1. Output loss, h,j,s."""
    if params is None:params=parameters()
    c,b,be=params
    # ceil-linear degree surplus <4 sum(deg P)=48; use L=lcm(1,...,n+48).
    lim=(1+delta)*LOG2E
    CLEAR=c+lim
    # 70*2^cl constant; n+48 accounts for endpoint rational divisions.
    C=7+(A+48*(1+delta))*LOG2E
    h=-F('-3.98332555')-CLEAR;j=b+CLEAR;s=b+F('3.9833270')
    # omega upper <2^190 Gmax^n, lower >2^(-36) Glo^n, proved by the stationary bracket.
    # m/8 minimum coefficient in front of positive first integral, b>=0 in log basis.
    jitter=F(1)
    mu0=max(j/h,s/h-1)
    K= max(1+C+be+j*(1+C+190)/h+jitter*j,
           39+be+s*(1+C+190)/h+jitter*s).__ceil__()
    assert mu0<mu, (float(mu0),float(mu))
    return K,h,j,s,mu0

def outputs():
    par=parameters()
    rows=[('0.00007','4.1160'),('0.000018','4.1158'),('0.000004','4.11574'),('0.0000002','4.11571'),('0.0006','4.118'),('0.001','4.120')]
    for ds,us in rows:
        delta,mu=F(ds),F(us)
        eps=delta-F('0.0000000193378')
        A=F('1.42620')**2/(4*eps)
        K,h,j,s,x=form(delta,A,mu,par)
        print('delta, exponent, certified loss bits, sharp upper exponent in billionths',ds,us,K,(x*10**9).__ceil__())

def exact_triple(n):
    # Integrate via U=x-35 and H=1225-U². D_j = integral H^(-j)dU.
    ns=powerlist(n); coef=[1]
    for a,p in zip(ns,P):
        # P(1225-H).
        q=[(-1)**j*sum(comb(i,j)*1225**(i-j)*p[i] for i in range(j,len(p))) for j in range(len(p))]
        for _ in range(a):coef=multiply(coef,q)
    assert len(coef)-1<=F(3*n,2)+2*sum(len(p)-1 for p in P)
    C=70*lcm(*range(1,n+4*sum(len(p)-1 for p in P)+1))
    for p,cvar,need in zip(primes,CONT,req):
        C*=p**max(0,need*n-sum(a*y for a,y in zip(ns,cvar)))
    sums=[]
    for U in (0,5,7):
        L=F(1,70);r=F(0);total=coef[n]*L;rational=F(0)
        for j in range(2,n+2):
            h=F(2*j-3,2450*(j-1))
            r=h*r+F(U,2450*(j-1)*(1225-U*U)**(j-1))
            L*=h;total+=coef[n+1-j]*L;rational+=coef[n+1-j]*r
        for i in range(n+1,len(coef)):
            j=i-(n+1)
            rational+=coef[i]*sum(F(comb(j,h)*1225**(j-h)*(-1)**h*U**(2*h+1),2*h+1) for h in range(j+1))
        sums.append((total,rational))
    assert sums[0][0]==sums[1][0]==sums[2][0] and not sums[0][1]
    V=[C*x for x in [sums[0][0],sums[1][1],sums[2][1]-sums[1][1]]]
    assert all(x.denominator==1 for x in V)
    return [x.numerator for x in V],C

def quad(n,nodes,a,b):
    from decimal import Decimal as D
    from math import cos,pi
    ns=powerlist(n);ans=0;half=(b-a)/D(2);mid=(b+a)/D(2)
    for j in range(nodes//2):
        x=D(str(cos(pi*(j+.75)/(nodes+.5))))
        for step in range(10):
            Pn,old=D(1),D(0)
            for i in range(1,nodes+1):Pn,old=((2*i-1)*x*Pn-(i-1)*old)/i,Pn
            der=nodes*(old-x*Pn)/(1-x*x)
            x-=Pn/der
        assert abs(Pn)<D('1e-150')
        w=2/((1-x*x)*der*der)
        for y in (mid+half*x,mid-half*x):
            t=(y-35)**2; val=D(1)
            for z,p in zip(ns,P):val*=at(p,t)**z
            ans+=half*w*val/(1225-t)**(n+1)
    return ans

def endpoint_audit():
    from decimal import localcontext,Decimal as D
    with localcontext() as ctx:
        ctx.prec=180
        for n in (1,3,5):
            I,C=exact_triple(n)
            vals=[(I[0]*(D(a)/b).ln()+j)/C for (a,b),j in zip(((4,3),(9,8)),I[1:])]
            assert vals[0]>0>vals[1]
            assert max(abs(quad(n,64,a,b)/v-1) for (a,b),v in zip([(D(35),D(40)),(D(40),D(42))],vals))<D('1e-70')
            print('n',n,'normalized integer triple bits',[abs(z).bit_length() for z in I], '64-node independent quadrature rel error < 1e-70')
if __name__=='__main__':
    exttest();outputs();endpoint_audit()
