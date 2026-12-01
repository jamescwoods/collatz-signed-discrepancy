"""Upper bound on an infinite-alphabet transfer pressure. All decisions are rational."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round9'))
from entropy9 import log2_bounds

G=2048
F=1<<13   # grid for actual factor 2^phase
S=1<<44   # partition weights
L=128
LAMBDA=Q(5,2)
ROT=Q(4150374993,10**10)
ERR=Q(2,10**9)
def ceiling(a,b): return -(-a//b)
def checked_rot():
    th,_=log2_bounds(Q(3))
    l,u=log2_bounds(Q(3))
    gap=Q(1,3*285820186)/Q('.69')
    assert max(abs(ROT-(2-l)),abs(ROT-(2-u)))+gap < ERR
    assert 2**15>16384
def powers(n,scale):
    """[floor(scale*2^(a/n)) lower enclosures for 0<=a<n]."""
    B=1<<90
    a,b=B,2*B
    target=2*B**n
    # Floating point only seeds an integer inequality; certify it by binary search.
    c=int(float(B)*(2**(1/n)))
    a,b=max(B,c-(1<<43)),min(2*B,c+(1<<43))
    assert a**n<=target<b**n
    while b-a>1:
        j=(a+b)//2
        if j**n<=target:a=j
        else:b=j
    y=B;tbl=[]
    for i in range(n):
        tbl.append(y*scale//B);y=(y*a)//B
    return tbl

@lru_cache(None)
def weights():
    vals=powers(G,F);base=powers(2*F,1<<56)
    a=[]
    for i,h in enumerate(vals):
        w=[S]
        for v in [1,3]:
            whole,frac=divmod(5*h*v,2*F)
            # exponent is 5*h*v/(2F); the table gives a lower denominator
            w.append(ceiling(S*(1<<56),base[frac]<<whole))
        # states 2 and higher combined; geometric upper bound (min jump exponent 4*5/2)
        w[2]=ceiling(1024*w[2],1023)
        a.append(w)
    return a

@lru_cache(None)
def logup(x):
    """2^-14 bits proven upwards, using a mantissa snapped to a 14-bit grid."""
    a,b=x.numerator,x.denominator
    d=a.bit_length()-b.bit_length()
    if d>=0:b<<=d
    else:a<<=-d
    if a<b: a*=2;d-=1
    idx=ceiling(a*(1<<14),b)
    return d+tablog(idx)
@lru_cache(None)
def tablog(idx):
    return Q((idx**4096).bit_length(),4096)-14

def average_pressure(G0=G,length=L):
    assert G%G0==0
    W=weights()
    # At time t the actual lifted continuous phase is in
    # [bin/G0 + t*ROT - E, (bin+1)/G0 + t*ROT + E].
    E=Q(1,16384)+length*ERR
    lo=[((t*ROT-E)*G).__floor__() for t in range(length+1)]
    hi=[((t*ROT+E)*G).__ceil__() for t in range(length+1)]
    stride=G//G0
    # zero source (value S) allows every first mark
    total=Q(0)
    for j in range(G0):
        Z=[S,0,0];b=j*stride
        for t in range(length):
            M=sum(Z);lower=b+lo[t];upper=b+stride+hi[t]
            bin_phase=lower%G if lower//G==upper//G else 0
            allow_drop=(t==0 or (b+stride+hi[t-1])//G >=lower//G)
            # if clock wraps, d=1 and predecessor excess cannot exceed current excess
            u0=Z[0]+(Z[1] if allow_drop else 0)
            u1=M if allow_drop else Z[0]+Z[1]
            _,w1,w2=W[bin_phase]
            Z=[u0,ceiling(u1*w1,S),ceiling(M*w2,S)]
        total+=logup(Q(sum(Z),S))
    return total/(G0*length)

def audit():
    checked_rot()
    p=average_pressure()
    w=weights()[0]
    s=logup(Q(S,S-sum(w[1:])))
    assert s<Q('.30')
    print('block grid, length, activity exponent, pressure upper millionths, seam upper millionths',
          G,L,LAMBDA,(p*10**6).__ceil__(),(s*10**6).__ceil__())
    for H,A,budget in [(64,Q('.082'),Q('.32')),(16384,Q('.082'),Q('.3086')), (64,Q('.083'),Q('.32')),(16384,Q('.083'),Q('.3086'))]:
        # 2^(1/H) <= 1+1/H by convexity.
        charge=p+LAMBDA*(1+Q(1,H))*A
        assert charge<budget
        print('initial mesh, excess, per-site bound in millionths, available',H,A,(charge*10**6).__ceil__(),budget)
    return p,s


def witness():
    """A legal binary excess process that nearly saturates the one-factor rate."""
    c0,c1=ROT-ERR,ROT+ERR
    lo=powers(G,F); w=weights()
    def expup(j):
        if j>=G:return Q(2)
        # accumulated lower recurrence error times F is <1 for G<=2048
        assert 8*G*F < (1<<90)
        return Q(lo[max(0,j)]+2,F)
    def activity(j):
        return Q(73*w[max(0,min(G-1,j))][1],72*S)
    def loss(p):
        return -p*logup(p)
    def ends(x,up):
        return Q((x*10**9).__ceil__() if up else (x*10**9).__floor__(),10**9)
    ent=Q(0); cost=Q(0)
    for j in range(G):
        a,b=Q(j,G),Q(j+1,G)
        # Only start pairs and singletons on intervals that are definitely eligible.
        # Other, O(ERR)-length, candidate intervals have zero activity.
        ls=max(0,min(b,1-c1)-max(a,c1))
        lp=max(0,b-max(a,1-c0))
        z=activity(j)
        if ls:
            p=z/(1+z)
            cost+=ls*ends(p*expup(j+1),True)
            ent+=ls*ends(loss(p)+loss(1-p),False)
        if lp:
            floor_y=((a+c0-1)*G).__floor__();ceil_y=((b+c1-1)*G).__ceil__()
            v=activity(floor_y); Z=1+v+v*z
            probs=[1/Z,v/Z,v*z/Z]
            cost+=lp*ends(probs[2]*expup(j+1)+(probs[1]+probs[2])*expup(ceil_y),True)
            ent+=lp*ends(sum(map(loss,probs)),False)
    assert ent>Q('.3100') and cost<Q('.084')
    print('legal binary law: upper mean and lower entropy rate in millionths',
          (cost*10**6).__ceil__(),(ent*10**6).__floor__())


def small_tests():
    from itertools import product
    from math import gcd
    num=0
    def zsum(phase,clock,top):
        vals=Q(0)
        for word in product(range(top+1), repeat=len(phase)):
            if any(c+v-u<1 for c,u,v in zip(clock,word,word[1:])):continue
            v=Q(1)
            for p,e in zip(phase,word):
                v*=Q(1,5+p)**((1<<e)-1)
            vals+=v
        return vals
    for m in range(3,8):
        k=(3**m).bit_length()
        if gcd(m,k)>1:continue
        for i in range(m):
            ranks=[(i-j*k)%m for j in range(4)]
            clocks=[(k+b-a)//m for a,b in zip(ranks,ranks[1:])]
            for n in (2,3,4):
                rs=ranks[:n];ds=clocks[:n-1];whole=zsum(rs,ds,3)
                for cut in range(1,n):
                    x=zsum(rs[:cut],ds[:cut-1],3);y=zsum(rs[cut:],ds[cut:],3)
                    assert Q(3,4)*x*y<=whole<=x*y
                    num+=1
                # brute top=3 is bounded above by capped-2 transfer with a true level-3 tail.
                cap=Q(0)
                for word in product(range(3),repeat=n):
                    if any(c+v-u<1 for c,u,v in zip(ds,word,word[1:])):continue
                    z=Q(1)
                    for e,r in zip(word,rs):
                        activity=Q(1,5+r)
                        z*=sum(activity**(2**k-1) for k in (2,3)) if e==2 else activity**(2**e-1)
                    cap+=z
                assert cap>=whole
    # Verify closure and phase rooting for all products of finite binary atoms at small slopes.
    rows=0
    for m in range(3,15):
        k=(3**m).bit_length()
        if gcd(k,m)>1:continue
        pos=[-k*j%m for j in range(m)]
        for mask in range(0,1<<m,2):
            ex=[(mask>>i)&1 for i in pos]
            ds=[(k+pos[(j+1)%m]-pos[j])//m+ex[(j+1)%m]-ex[j] for j in range(m)]
            if min(ds)<1: continue
            K=C=0
            for u in ds: C=3*C+(1<<K);K+=u
            xx=x=Q(C,(1<<K)-3**m);h=0
            for j,u in enumerate(ds):
                n=(3*x.numerator+x.denominator);d=(n&-n).bit_length()-1
                assert d==u and h==pos[j]+m*ex[j]
                x=(3*x+1)/(1<<d);h+=m*d-k
            assert x==xx and h==0
            rows+=1
    print('direct finite pressure seams and rational words',num,rows)
if __name__=='__main__':
    audit()
    witness()
    small_tests()
