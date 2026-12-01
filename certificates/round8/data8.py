"""Independent finite arbitrary-gcd audit. Python 3.8+, standard library only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product
from math import gcd


def row(q,w):
    K=sum(w); M=len(w); D=2**K-q**M
    C=sum(q**(M-1-i)*2**a for i,a in enumerate(accumulate((0,)+tuple(w[:-1]))))
    x=F(C,D); b=x.denominator; a=x.numerator; orbit=[]
    for d in w:
        orbit.append(a)
        u=q*a+b
        assert u%2**d==0 and (u//2**d)%2
        a=u//2**d
        assert gcd(a,b)==1
    assert a==orbit[0]
    return b,orbit


@lru_cache(None)
def root(m,n):
    """Rational outward bounds for 2**(n/m) of width <= 2^-70 (n>=0)."""
    bits=70
    target=1<<(bits*m+n); lo=1<<bits; hi=1<<(bits+n//m+1)
    while hi>lo+1:
        h=(hi+lo)//2
        if h**m<=target:lo=h
        else:hi=h
    return F(lo,1<<bits),F(lo if lo**m==target else hi,1<<bits)


def audit(q,w):
    b,x=row(q,w); M=len(w); K=sum(w); g=gcd(M,K); m=M//g;k=K//g
    assert len(set(x))==M
    u=pow(q,m,b)*pow(2,-k,b)%b
    ord_b=next(j for j in range(1,g+1) if pow(u,j,b)==1%b)
    H=[m*s-i*k for i,s in enumerate(accumulate((0,)+w[:-1]))]
    hmin=min(H); H=[v-hmin for v in H]; hmax=max(H)
    if (1<<(hmax//m))-1<=q:
        assert ord_b==g
        for i in range(m):
            residues={(2**(H[j]//m)*x[j])%b for j in range(M) if H[j]%m==i}
            assert len(residues)==g
    if q**m>=2**k or hmax>2*m:return
    assert min(x)*q*(2**k-q**m)<=b*m*2**k
    # Stronger maximum bound via the exact stationary convex-combination formula.
    lam_lo,lam_hi=root(m,k); span_lo,span_hi=root(m,hmax)
    assert max(x)*(lam_hi-q)<=b*span_lo
    y=[xj*2**(hj//m) for xj,hj in zip(x,H)]
    for j in range(M):
        t=(j+1)%M
        d=(k+H[t]%m-H[j]%m)//m
        assert m*d==k+H[t]%m-H[j]%m
        assert (1<<d)*y[t]==q*y[j]+b*(1<<(H[j]//m))
    mismatch=False; changes=0
    for o,h in enumerate(H):
        if h:continue
        rank_to_time={}
        for j in range(-(m//2),(m+1)//2):
            J=(o+j)%M; i=H[J]%m
            rank_to_time[i]=J
            tlo,thi=root(m,i); err=max(abs(tlo*y[J]-x[o]),abs(thi*y[J]-x[o]))
            if j:
                # Unflattened error for z relative to z_0. Outward arithmetic.
                assert err*lam_hi<=abs(j)*b*(span_lo-1)
            else: assert err==0
        assert len(rank_to_time)==m
        for i,J in rank_to_time.items():
            for h in range(1,m+2):
                true=(J-h)%M; fake=rank_to_time[(i+h*k)%m]
                assert H[true]%m==H[fake]%m
                if H[true]//m!=H[fake]//m:
                    mismatch=True
                    changes+=1
    return (m,k,hmax,mismatch,changes,max(H[j] for j in range(M) if H[j]%m==0)>0)


def census():
    for q in (3,5):
        counts=Counter(); by_period=Counter()
        for M in range(2,9):
            for w in product(range(1,5),repeat=M):
                if gcd(sum(w),M)==1 or any(w[j:]+w[:j]<=w for j in range(1,M)):
                    continue
                test=audit(q,w)
                if test is None:continue
                m,k,h,mismatch,count,marked0=test
                by_period[M]+=1; counts['rows']+=1;counts['m=1']+=m==1
                counts['K>=2M']+=k>=2*m;counts['rank0 mark']+=marked0
                counts['seam mismatch']+=mismatch;counts['seam triples']+=count
        print('q=',q, 'M,count', sorted(by_period.items()),'total',dict(counts))


def examples():
    for q,w in [(3,(1,)),(3,(1,2)),(3,(1,1,1,2,1,1,4)),(3,(1,1,3)),(3,(1,2,2)),(3,(3,2,1,2,2,2,1)),(3,(3,)),(3,(1,1,1,1,1,1,5)),(5,(1,3,3)),(5,(1,1,5)),(3,(2,2,2,1,2,1))]:
        b,x=row(q,w); M=len(w);K=sum(w);g=gcd(M,K);m=M//g;k=K//g
        H=[m*s-i*k for i,s in enumerate(accumulate((0,)+w[:-1]))]
        if M>1:audit(q,w)
        print(q,w,F(x[0],b),'g,m,k,span=',g,m,k,F(max(H)-min(H),m))
    for g in range(2,30):
        w=(3,1)+(2,)*(g-2); b,x=row(3,w)
        assert b==4**g-3**g
        assert x[0]==b+4*3**(g-2)
        assert audit(3,w)[3]
    for m,k in ((3,5),(5,8),(8,13),(17,27)):
        for g in range(2,8):
            a=[-(-j*k//m)+int(j==m) for j in range(g*m+1)]
            w=tuple(t-s for s,t in zip(a,a[1:])); assert min(w)>=1
            mm,kk,h,bad,_,marked=audit(3,w)
            assert (mm,kk,h,bad,marked)==(m,k,m,True,True)
    print('single lifted rank-zero families verified for 28 fixed m=1 periods and 24 multi-lap examples')


if __name__=='__main__':
    examples();census()
