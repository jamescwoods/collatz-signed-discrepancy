"""No-span rational denominator, lifted moment and signed stencil certificates."""
from fractions import Fraction as F
from math import gcd, ceil
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'round9'))
from entropy9 import log2_bounds
TH=F('1.58496')
P=F('5.132')
H=F(3,2)
MESH=1024
MINM=1<<22
CLO,CHI=F('.41502'),F('.41505')

def log_upper(x):
    v=x-1
    assert 0<=v<1
    return (v-v*v/2+v**3/3)/F('.69314718')

def site(a):
    return 1+a+a**3/(1-a**4)

def dimer(a,b):
    A,B=site(a),site(b)
    return B+a*(B-1)+(A-1-a)*(B-1-b)

def down_weight(s):
    # Test every floating point proposal by an exact integer comparison.
    r=1024
    a=int(r*2**(s/MESH))
    assert a**MESH <= r**MESH<<s < (a+1)**MESH
    z=1<<20
    b=ceil(z*2**(-3*a/r))
    assert (b-1)**r << (3*a) < z**r <= b**r << (3*a)
    return F(b,z)

def pressure():
    aa=[down_weight(j) for j in range(MESH)]
    f=F(0)
    for j,a in enumerate(aa):
        l,r=F(j,MESH),F(j+1,MESH)
        if r>=CLO and l<=1-CLO: f+=log_upper(site(a))
        if r>=1-CHI:
            t=max(0,int((j+MESH*(CLO-1)).__floor__()))
            f+=log_upper(dimer(a,aa[t]))
    f*=F(1,MESH)+F(1,MINM)
    # h0(m) >= 1/ln2 - 1/m by lower Riemann sums.
    assert sum((2*F(1,3)**(2*j+1)/(2*j+1) for j in range(15)),F())>F('.69314718')
    assert sum((2*F(1,3)**(2*j+1)/(2*j+1) for j in range(15)),F())+2*F(1,3)**31/(31*(1-F(1,9)))<F('.693147181')
    assert log2_bounds(F(3))[0]>TH and 2-log2_bounds(F(3))[0]<CHI
    assert 2-log2_bounds(F(3))[1]-F(1,100000)>CLO
    delta=H-1/F('.693147181')+F(1,MINM)
    raw=f+3*delta
    print('rank-weighted unbounded dimer pressure (millionths, rounded up)',ceil(f*10**6), 'mark entropy',ceil(raw*10**6))
    return raw

def denominator():
    raw=pressure()
    eps=F(1,4096)
    rho=F(ceil((raw+eps)*10**6),10**6)
    exp=TH/rho-P
    # All range 1: large m, near theta
    assert exp>F('1.45')
    # log2(l+1)<=l/4096+13, for instance tangent at 4096 stretched.
    assert TH > F(3,2) and F(2,3)<F('.69314718')
    # h(Y|3^l)>log M-2; T<=2L(l+1); boundary penalty <1.
    # choose l<= (log b+73+P log m)/theta+1.
    constant=73+(3+11+13+rho)*F('1.585')/rho
    assert constant<280
    print('near-slope power lower (millionths)',int(exp*10**6),'prefactor loss <',ceil(constant),'bits')
    # m<MINM or |k/m-theta|>1e-5: mean-height cap 2^186 or 2^17.
    assert 73+22*P<186
    assert 3*F('.69314718')/100000>H/F(2**17)
    # m >= 2: take activity 1/4, h0(m) >= (1+sqrt(2))/2
    # also true from Bernoulli convexity / h0 increases continuously in m.
    assert F('1.4142')**2<2
    hs=log2_bounds(site(F(1,4)))[1]+2*(H-(1+F('1.4142'))/2)
    hsmall=F('.94')
    assert hs+eps<hsmall
    assert TH/hsmall>F('1.65') and 186+(2+13+2+hsmall)*F('1.585')/hsmall<225
    # m=1: k>=2, single clock; no phase loss. Forward marks recover start mod 2^{k l}.
    # choose l <= (log b + 1)/k +1, and log Z at activity 1/2
    h1=log2_bounds(site(F(1,2)))[1]+F(1,2)
    assert h1<F('1.22') and 2/h1>F('1.63')
    print('bounded or well-separated m>=2: charge <.94, exponent >1.65; m=1 forward exponent >1.63')

def refined():
    # A finer positional alphabet gives a second certificate at power 3/2.
    L=1<<15; S=1<<44; T=1<<85; cut=1<<40; w=1<<20
    lam=F(95,32); ln=F(6931471805599,10**13)
    assert sum((2*F(1,3)**(2*j+1)/(2*j+1) for j in range(20)),F())>ln
    c0=F(41503748,10**8); c1=F(41503751,10**8); tlo,thi=log2_bounds(F(3))
    assert 2-thi-F(1,10**8)>c0 and 2-tlo<c1
    step=int(T*(1+ln/L+ln**2/(2*L*L)))
    vals=[];y=T
    for _ in range(L):
        q=y*w//T
        arg=int(S*lam*ln*q/w)
        v=acc=S
        for j in range(1,25):
            v=v*arg//(j*S)
            acc+=v
        vals.append(F(-(-S*S//acc),S))
        y=y*step//T
    def lup(z):
        # Directed fixed-point at all seven terms of log(1+x).
        x=z-1; assert 0<=x<1
        low=(x*S).__floor__(); hi=(x*S).__ceil__()
        pl=low;ph=hi;g=0
        for j in range(1,8):
            if j%2:g+=-(-ph//j)
            else:g-=pl//j
            pl=pl*low//S
            ph=-(-ph*hi//S)
        return ceil(g/ln)
    total=0
    for j,a in enumerate(vals):
        if F(j+1,L)>=c0 and F(j,L)<=1-c0: total+=lup(site(a))
        if F(j+1,L)>=1-c1:
            i=max(0,(j+L*(c0-1)).__floor__())
            total+=lup(dimer(a,vals[i]))
    f=F(total,S)*(F(1,L)+F(1,cut))
    rho0=f+lam*(H-1/F('.693147181')+F(1,cut))
    rho=F(ceil((rho0+F(1,2**20))*10**9),10**9)
    # Use the stated rounded banked all-m exponent 4.131375 (larger than exact power).
    pow0=F('5.131375'); gt=tlo/rho-pow0; loss=73+F('1.585')*(3+16+20+rho)/rho
    assert gt>F('1.5004') and loss<335
    # Small-m height 2^279, entropy .94 as above. Well-separated m same.
    assert 73+40*pow0<279 and 3*F('.69314718')/10**8>H/F(2**28)
    assert 279+F('1.585')*(2+13+2+F('.94'))/F('.94')<310
    print('refined pressure, raw symbol charge and total (ceil billionths)',*[ceil(a*10**9) for a in (f,rho0,rho)])
    print('all-m near-slope refined exponent floor millionths',int(gt*10**6),'prefactor loss <',ceil(loss),'bits; b>2^-335 M^(3/2)')
    for mu0,c0,gain,loss_cap in [('4.120',5528,'1.51',5800),('4.1160',55403,'1.515',55700),('4.115600',3851,'1.516',4200)]:
        improved=tlo/rho-1-F(mu0)
        cc=c0+F('1.585')*(39+rho)/rho
        assert improved>F(gain) and cc<loss_cap
        print('Round 11 log-form exponent',mu0,'denominator exponent >',gain,'raw gain millionths',int(improved*10**6),'loss <',ceil(cc),'bits')


def relative():
    eps=F(1,4096); a=F(1,32)
    rho=log2_bounds(site(a))[1]+5*F(1,32)+eps
    slope=TH/rho-P
    loss=73+F('1.585')*(16+rho)/rho
    assert slope>F('2.74') and loss<202
    print('Delta_h<=1/32 all m: denominator exponent lower (millionths)',int(slope*10**6),'prefactor loss <',ceil(loss),'bits')

def moment():
    # Unbounded squared costs at frequency of radius one and mean Y ≤ E Y².
    A=F(67,1000); t=F(1112,10000)
    # The weights at e=0,1,2,... are t^(0,1,9,49,...).
    z=1+t+t**9/(1-t**40); z2=1+t*t+t**18/(1-t**80)
    D=(z*z+z2)/2
    def U(q):
        l,h=log2_bounds(q)
        return F(ceil(h*10**10),10**10)
    def L(q):
        l,h=log2_bounds(q)
        return F((l*10**10).__floor__(),10**10)
    # c Ldimers + (1-2c)Lsingle; compare conservative endpoints separately.
    c0=F('.415037496'); c1=F('.415037501')
    rate=(1-2*c0)*U(z)+c1*U(D)+A*U(1/t)
    assert rate<F('.3081')
    assert F(1)/F('.69314718')+2*A<F(9,5)
    assert F(1,3*285820186)/F('.69314718')<F(2,10**9)
    lo,hi=log2_bounds(F(3)); assert 2-hi-F(2,10**9)>c0 and 2-lo<c1
    print('unbounded E[(2^e-1)^2] <= .067 contradiction: bit rate (millionths, upper)',ceil(rate*10**6),'vs 308600')
    # Limiting proportions on actual legal binary rational masks at density .067.
    from collections import defaultdict
    from itertools import product
    for r,n in [(1,1),(2,3),(3,7),(4,13)]:
        dist={0:F(1)}
        for sg in [1]*((n+1)//2)+[-1]*(n//2):
            new=defaultdict(lambda:F(0))
            for w,q in dist.items():
                new[w]+=q*(1-A); new[w+sg]+=q*A
            dist=new
        ent=sum(-q*U(q) for q in dist.values()); assert sum(dist.values())==1
        if r>=2:assert ent>r*F('1.585')/P
        print('r',r,'signed marginal on independent tile mask, entropy >',int(ent*10**6),'millionths')

def controls():
    from itertools import product
    from collections import Counter
    from math import gcd
    sys.path.insert(0,str(ROOT/'round10'))
    from controls10 import cycle,word_from_start,dyadic,Q
    answer=0; rates=0; directed=0
    cases=[(3,F(z)) for z in ('-1','-5','-17','1/5','19/5','23/5','2471/295','233/101','3293/1201','187/5','-2059/139')]+[(5,F(z)) for z in (1,13,17)]
    for q,x in cases:
        word=word_from_start(q,x)
        M=len(word);K=sum(word);gg=gcd(K,M);m=M//gg;k=K//gg
        span,E,g,b,nums=cycle(q,word)
        Yn=[y*(1<<e) for y,e in zip(nums,E)]
        assert len(set(Yn))==M and all((abs(y)&-abs(y)).bit_length()-1==e for y,e in zip(Yn,E))
        d=[word[t]+E[t]-E[(t+1)%M] for t in range(M)]
        for l in range(1,2*M+1):
            for j in range(M):
                u=j; A=1; add=0
                for h in range(l):
                    t=(j+h)%M
                    add=q*add+b*A*(1<<E[t])
                    A<<=d[t]
                v=(j+l)%M
                assert A*Yn[v]==q**l*Yn[u]+add
                assert Yn[v]%(q**l)==add*pow(A,-1,q**l)%(q**l)
                assert Yn[u]%A==(-add)*pow(q,-l,A)%A
                directed+=1
        if x>0:
            h=[m*sum(word[:j])-k*j for j in range(M)]; h=[a-min(h) for a in h]
            # All mathematical comparisons are verified outward using midpoint-free enclosures.
            hbound=sum(dyadic(n,m)[1] for n in h)
            if hbound<=H*M*Q and q==3:
                # compare b*2^256 > M^(147/100)
                assert (b<<256)**100 > M**147
                rates+=1
    # Exhaust all legal binary rank codes on the coprime upwards slopes m<=12 and
    # compare the strict/d=1 pairs against the computed rational cycle.
    for m in range(3,13):
        k=(3**m).bit_length()
        if gcd(k,m)>1 or not 3*m<2*k<4*m:continue
        ranks=[(-k*j)%m for j in range(m)]
        d=[(k+ranks[(j+1)%m]-ranks[j])//m for j in range(m)]
        seen=set()
        for j in range(m):
            if d[j]==1:
                ends={j,(j+1)%m}
                assert not (seen&ends);seen|=ends
        for e in product((0,1),repeat=m-1):
            E=(0,)+e;w=[di+E[(i+1)%m]-E[i] for i,di in enumerate(d)]
            if min(w)<1:continue
            span,marks,g,b,nums=cycle(3,w)
            assert tuple(marks)==E and g==1 and min(nums)>0
            answer+=1
    print('finite legal rational masks',answer,'bidirectional congruences',directed,'positive hbar<=3/2 controls',rates)

if __name__=='__main__':
    denominator();refined();relative();moment();controls()


