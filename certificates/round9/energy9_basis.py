"""Exact rank/time basis, average gcd, spectral and rational profile checks."""
from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt
from itertools import product
from geometry9 import restrict,gains,TH,H,PM
from energy9_controls import control
from random import Random

def solve(m,k,Q):
    # Use the exact norm in coordinates (h/Q,T/(m/Q)).
    def dot(x,y):return x[0]*y[0]*m**2+x[1]*y[1]*Q**4
    p=(m,0); q=(-k,1)
    while True:
        if dot(p,p)>dot(q,q):p,q=q,p
        denom=dot(p,p); a=(2*dot(p,q)+denom)//(2*denom)
        if a==0:break
        q=tuple(j-a*i for i,j in zip(p,q))
    det=p[0]*q[1]-p[1]*q[0]
    assert abs(det)==m
    d=dot(p,p); e=dot(q,q)
    t=m*Q**2
    assert d<=e and 4*dot(p,q)**2<=d*d
    # lambda_1^2 <= 2/sqrt(3), lambda_2^2 <= 1/lambda_1^2 + lambda_1^2/4.
    # Normalizing divides dot by m^2 Q^2; normalized determinant is one.
    A=m*m*Q*Q
    assert 3*d*d<=4*A*A and 4*d*e<=4*A*A+d*d
    for v in (p,q):assert (v[0]+k*v[1])%m==0
    return p,q,det//m

def powmap(m,k,b,v):
    h,T=v
    return pow(3,T,b)*pow(2,-((k*T+h)//m),b)%b

def order(x,b):
    t=1
    while pow(x,t,b)!=1:t+=1
    return t

def lattice_audit():
    settings=orders=matches=0
    for m in range(3,76):
        for k in range(1,m):
            if gcd(k,m)>1:continue
            for Q in {1,2,isqrt(m),max(1,isqrt(isqrt(m)))}:
                a,c,sign=solve(m,k,Q);settings+=1
                if m>22 or k%4!=1:continue
                for b in [5,7,11,13,25,49]:
                    z=powmap(m,k,b,a);w=powmap(m,k,b,c)
                    assert pow(z,c[1],b)*pow(w,-a[1],b)%b==pow(2,-sign,b)
                    for U in [-3,1,2]:
                        R=7; rho=3
                        ords=max(order(pow(z,U,b),b),order(pow(w,U,b),b))
                        if ords<rho:
                            assert pow(2,abs(U)*2,b)==1
                        else:
                            obs=Counter(pow(z,U*i,b)*pow(w,U*j,b)%b for i,j in product(range(R),repeat=2))
                            assert max(obs.values())<=R*((R-1)//ords+1)
                            for target in (1,2,3):matches+=obs[target]
                        orders+=1
    return settings,orders,matches

def hull(gamma,display=False):
    beta=F(1,3); slack=F(1,100000);cuts=list(map(F,[1,2,3,4]))+[F(17,4),F(5),PM]
    for l,u in zip(cuts,cuts[1:]):
        poly=[(l,F(0)),(u,F(0)),(u,F(1)),(l,F(1))]
        lines=list(gains(l,u))
        if l>=4 and l<5:lines.append((F(2,3),F(2,3),F(1,3) if l>=F(17,4) else 0,H[4]))
        for c,a,b,h in lines:
            cost=h*beta
            poly=restrict(poly,TH*a-cost,TH*b-gamma*cost,gamma*cost-TH*c+slack)
        if display: print(l,u,'remaining vertices',len(poly),'slack',slack)
        if poly:return True
    return False

def spectrum():
    roots={1:[1],2:[1,-1],3:[1,F(-1,2),F(-1,2)],4:[1,0,-1,0],6:[1,F(1,2),-F(1,2),-1,-F(1,2),F(1,2)]}
    number=0
    for n,cs in roots.items():
        for j,k,D in product(range(n),range(n),range(3,7)):
            ns=Counter(v-w for v,w in product(range(D),repeat=2));N=D*D
            cos=lambda j:cs[j%n]
            moment=lambda l:sum(w*cos(l*u) for u,w in ns.items())/F(N)
            a1,a2,b1,b2=map(moment,(j,2*j,k,2*k))
            E=sum(w*t*(2-2*cos(j*u))*(2-2*cos(k*v))*(2-2*cos(j*u-k*v)) for u,w in ns.items() for v,t in ns.items())/F(N*N)
            assert E==6-4*a1*(1-b2)-4*b1*(1-a2)-2*(a2+b2+a2*b2)<=6
            number+=1
    return number

def complete_cycle_tests():
    """No torus repetition of a reference-lap history: all taps use true time."""
    from geometry9 import rootcache
    samples=congruences=0
    for m,k,b in ((23,37,295),(31,49,101),(17,27,119),(41,65,55)):
        inv=pow(-k,-1,m); sheet=powmap(m,k,b,(0,m));g=order(sheet,b);M=m*g
        phase=lambda j: -k*j%m
        term=lambda j: powmap(m,k,b,(phase(j),j))
        f=[rootcache((i,m)) for i in range(m)]
        E,F1,_=solve(m,k,max(2,isqrt(isqrt(m))))
        for h,T in [E,F1,tuple(x+y for x,y in zip(E,F1))]:
            if h==0:continue
            for T0 in (inv,inv+m):
                z=powmap(m,k,b,(h,T)); w=powmap(m,k,b,(1,T0))
                for U,V in product((-2,1,2),repeat=2):
                    if h*U==V:continue
                    coeff=Counter()
                    for i,x in ((1,1),(0,-1)):
                        for j,y in ((1,1),(0,-1)):
                            for l,n,s in ((1,0,1),(0,1,-1)):
                                coeff[(i+l,j+n)]+=x*y*s
                    for j0 in range(min(3,m)):
                        for irank in range(m):
                            J=inv*irank%m+j0*m
                            taps=[(i*U*T+j*V*T0,irank+i*U*h+j*V,sgn) for (i,j),sgn in coeff.items() if sgn]
                            if min(r for t,r,c in taps)<0 or max(r for t,r,c in taps)>=m:continue
                            for t,r,c in taps:assert phase(J+t)==r
                            ea=pow(z,U,b); eb=pow(w,V,b); fac=(ea-1)*(eb-1)*(ea-eb)
                            assert (sum(sgn*term((J+t)%M) for t,r,sgn in taps)-term(J)*fac)%b==0
                            congruences+=1
                            # Periodic 1-Lipschitz fields: moment, block, and staggered.
                            for noise in (lambda j:min(j,M-j),lambda j:min(j,M-j)//3,lambda j:j%2 if M%2==0 else min(j,M-j)%2):
                                base=noise(J%M); error=F(); rad=F()
                                for t,r,c in taps:
                                    d=c*(noise((J+t)%M)-base);fl,fh=f[r]
                                    error+=d*fl;rad+=abs(d)*(fh-fl)
                                # Four applications of a short oriented difference.
                                # For |hU|<m, f^rank <=1, |1-f^(hU)|<=2|hU|/m.
                                # Other tap times deviate by at most |UT|+2|VT0|.
                                cap=4*(2*abs(U*T)+F(2*abs(U*h)*(abs(U*T)+2*abs(V*T0)),m))
                                assert abs(error)+rad<=cap
                                samples+=1
    return samples,congruences

if __name__=='__main__':
    print('exact weighted basis, low-order and unit-target counts:',*lattice_audit())
    print('two independent time frequencies, exact:',spectrum())
    print('full-period perturbed error and modular lift checks:',*complete_cycle_tests())
    assert not hull(F('1.359'),True)
    assert TH>F('1.359') and 3*TH-PM/2>F('1.359')
    print('standalone gamma 1.359, all cells infeasible')
