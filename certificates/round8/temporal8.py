"""Exact audit of temporal stencils on every sheet of a rational orbit."""
from fractions import Fraction as F
from itertools import accumulate, product
from math import factorial, gcd, prod

from data8 import root, row


def mul(f,g):
    c=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            c[i+j]+=a*b
    return tuple(c)


def coeff(steps):
    f=(1,)
    for d in steps:
        f=mul(f,(-1,)+(0,)*(d-1)+(1,))
    return f


def case(q,w,totals,witnesses):
    M=len(w);K=sum(w);g=gcd(M,K);m=M//g;k=K//g
    if g==1 or q**m>=2**k or m<2:return
    H=[m*s-j*k for j,s in enumerate(accumulate((0,)+w[:-1]))]
    mn=min(H);H=[v-mn for v in H];hmax=max(H)
    if hmax>2*m:return
    b,x=row(q,w)
    Y=[a*2**(h//m) for a,h in zip(x,H)]
    iof=[h%m for h in H]
    A=pow(q,m,b)*pow(2,-k,b)%b
    assert next(j for j in range(1,g+1) if pow(A,j,b)==1%b)==g
    tau=(-pow(k,-1,m))%m
    # cyclic distance, sign-independent.
    time0=H.index(0); X=x[time0]
    # B=2^(-k/m)*(2^span-1), outward enclosure.
    qlo,qhi=root(m,k);spanlo,spanhi=root(m,hmax)
    Blo=(spanlo-1)/qhi
    for steps in ((),(1,), (1,1), (2,), (1,2)):
        f=coeff(steps); degree=len(f)-1
        if degree>=m:continue
        # Absolute geometric multiplier |P(2^(-1/m))| in exact intervals.
        vlo=vhi=F(1)
        for d in steps:
            dlo,dhi=root(m,d)
            vlo*=1-1/dlo
            vhi*=1-1/dhi
        signed=(-1)**len(steps)
        for s in (-1,0,1,2):
            T=tau+s*m;D,rem=divmod(k*T+1,m)
            assert rem==0
            v=pow(q,T,b)*pow(2,-D,b)%b
            assert 2*pow(v,m,b)%b==pow(A,T,b)
            pv=sum(a*pow(v,t,b) for t,a in enumerate(f))%b
            red=b//gcd(b,pv)
            z=next(j for j in range(1,g+1) if pow(A,j,red)==1%red)
            name=(q,w,b,g,steps,s,pv,z)
            tags={'tested'}
            if pv==0:tags.add('zero')
            if 1<gcd(b,pv)<b:tags.add('partial gcd')
            if 1<z<g:tags.add('partial order')
            if z==1 and g>1:tags.add('entire order lost')
            if z==g:tags.add('full order')
            if gcd(b,pv)>=10 and gcd(b,pv)<b:tags.add('large gcd')
            for tag in tags:
                totals[tag]=totals.get(tag,0)+1
                if tag not in witnesses:witnesses[tag]=name
            for i in range(m-degree):
                base=iof.index(i); pts=[]
                for l in range(g):
                    J=(base+l*m)%M
                    value=sum(a*Y[(J+h*T)%M] for h,a in enumerate(f));pts.append(value)
                    assert (value-Y[J]*pv)%b==0
                    # Geometric approximation anchored at the actual sheet and center time J.
                    model=signed*Y[J]
                    if steps:
                        err=max(abs(value-model*vlo),abs(value-model*vhi))
                        close=sum(h*abs(a) for h,a in enumerate(f))*abs(T)*b*Blo
                        assert err<=close
                    else:assert value==model
                    # Transfer to the original global root by the actual finite circular distance.
                    if degree==0 and J==time0:continue
                    ilo,ihi=root(m,i); global_lo=F(X,1)*vlo/ihi; global_hi=F(X,1)*vhi/ilo
                    err=max(abs(value-signed*global_lo),abs(value-signed*global_hi))
                    dist=(J-time0)%M; dist=min(dist,M-dist)
                    lower_rhs=(sum(h*abs(a) for h,a in enumerate(f))*abs(T) + dist*vlo/ihi)*b*Blo
                    assert err<=lower_rhs
                assert len({p%b for p in pts})==z
                assert len(set(pts))>=z


def enumerate_rows():
    for q in (3,5):
        totals={};witnesses={}
        for M in range(2,11):
            for w in product((1,2,3),repeat=M):
                if gcd(M,sum(w))==1 or any(w[h:]+w[:h]<=w for h in range(1,M)):continue
                case(q,w,totals,witnesses)
        print('q',q,'totals',dict(sorted(totals.items())))
        print('entries are q, word, denominator, gcd, spacings, s, P(v) mod b, recovered order')
        for tag in sorted(witnesses):
            print(' ',tag,witnesses[tag])


def test_order_losses():
    # Long spacings in these three examples test ONLY the modular claim.
    cases=[(5,(1,3,3,3),18,399,1),(3,(1,3,3,3),40,41,1),
           (3,(1,2,3,2,3,3,3,3),48,1105,2)]
    for q,w,d,loss,order in cases:
        b,x=row(q,w);g=gcd(len(w),sum(w));m=len(w)//g;k=sum(w)//g
        t=(-pow(k,-1,m))%m;u=pow(q,m,b)*pow(2,-k,b)%b
        v=pow(q,t,b)*pow(2,-(k*t+1)//m,b)%b
        assert 2*pow(v,m,b)%b==pow(u,t,b)
        a=gcd(b,pow(v,d,b)-1); red=b//a
        z=next(j for j in range(1,g+1) if pow(u,j,red)==1%red)
        assert (a,z)==(loss,order)
        print('modular stress only: q,b,d,gcd,retained-order',q,b,d,a,z)
    count=0
    # No use of the existence of a matching rational row for these synthetic moduli.
    for q,m,k in [(3,3,5),(3,6,11),(5,3,7)]:
        t=(-pow(k,-1,m))%m
        for b in (5**8,7**6,11**4,7**2*13**3,17*23*29,943,1042015):
            if gcd(b,2*q)>1:continue
            u=pow(q,m,b)*pow(2,-k,b)%b
            v=pow(q,t,b)*pow(2,-(k*t+1)//m,b)%b
            assert 2*pow(v,m,b)%b==pow(u,t,b)
            for d in (1,2,3,5):
                for L in (2,3,4):
                    for S in (1,3,7,11):
                        a=prod(gcd(pow(v*pow(u,h,b),d,b)-1,b) for h in range(S))
                        const=(1<<(d*factorial(L)))-1
                        assert a**L<=const**(L*S)*b**(L+S)
                        count+=1
    print('exact geometric-mean gcd inequalities',count)


if __name__=='__main__':
    enumerate_rows()
    test_order_losses()
