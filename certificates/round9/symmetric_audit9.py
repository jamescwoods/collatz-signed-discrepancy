"""Exact stationary-point and endpoint audit of the three-factor symmetric integral.
Only the independent quadrature cross-check uses Decimal arithmetic.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, gcd, lcm
from functools import reduce

def multiply(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def at(p,x):
    s=0
    for c in reversed(p):s=s*x+c
    return s

def rem(p,q):
    p=list(map(F,p))
    while len(p)>=len(q):
        a=p[-1]/q[-1]; j=len(p)-len(q)
        for i,c in enumerate(q):p[i+j]-=a*c
        while p and p[-1]==0:p.pop()
    return p

def derivative(p):return [i*c for i,c in enumerate(p) if i]

def sturm(p):
    v=[p,derivative(p)]
    while v[-1]:
        s=rem(v[-2],v[-1])
        if not s:break
        v.append([-c for c in s])
    return v

def signs(st,x):
    return [1 if v>0 else -1 for p in st if (v:=at(p,x))!=0]

def variation(seq):return sum(a!=b for a,b in zip(seq,seq[1:]))

def isolate(p,a,b):
    a,b=F(a),F(b)
    for _ in range(30):
        t=(a+b)/2
        if at(p,a)*at(p,t)<0:b=t
        else:a=t
    return a,b

def bounds_G(lo,hi):
    # This routine is only used in intervals disjoint from 0,25,49.
    assert all(not lo<=v<=hi for v in (0,25,49))
    lo1=hi1=1
    for v in (0,25,49):
        lo1*=min(abs(lo-v),abs(hi-v))
        hi1*=max(abs(lo-v),abs(hi-v))
    return lo1/(1225-lo)**2,hi1/(1225-hi)**2

def derivative_audit():
    f=[0,1225,-74,1]
    P=[1500625,-180075,3675,-1]
    for n in (0,1,3,5):
        # n=0 denotes the limiting profile G, not an integral of degree zero.
        v=P if n==0 else [n*a+b for a,b in zip(P,f)]
        while not v[-1]: v.pop()
        s=sturm(v)
        s0,s49=signs(s,0),signs(s,49)
        assert variation(s0)-variation(s49)==2
        boxes=[isolate(v,10,11),isolate(v,38,39)]
        for a,b in boxes:
            assert variation(signs(s,a))-variation(signs(s,b))==1
        print('n='+str(n) if n else 'limiting G','Sturm',s0,s49,'dyadic max brackets x 10^9:',[(int(a*10**9),int(b*10**9)+1) for a,b in boxes])
        if n==0:
            assert all(bounds_G(a,b)[1]<F(3975,10**6) for a,b in boxes)
    for j in range(10500,10700):
        assert bounds_G(F(j,1000),F(j+1,1000))[0]>F(397,100000)
    # Algebraic Sturm proof for every n>=2, by cross-multiplied polynomial identities.
    # Both remainders below are explicitly printed in symmetric_audit9.md.
    # Identity degrees in n after clearing denominators are <=8; nine values suffice.
    for n in range(2,11):
        p=[n*a+b for a,b in zip(P,f)]
        s=sturm(p)
        assert s[2]==[F(2*(324135000*n*n-2160900*n+45325),9*(n-1)),F(-2*(12965400*n*n+1801),9*(n-1))]
        assert s[3]==[F(-1944810000*(n-1)*(155584800*n**4+21609*n*n+2*n+1),(12965400*n*n+1801)**2)]
    print('Global amplitude < 3975/10^6; local amplitude > 397/10^5 on [10.5,10.7].')

def scaled_integrals(n):
    # u=x-35, A=1225, C=A-u^2. Rewrite F=(1225-C)(1200-C)(1176-C).
    A=1225
    p=reduce(multiply,([A-v,-1] for v in [0,25,49]),[1])
    coeff=[1]
    for _ in range(n):coeff=multiply(coeff,p)
    Q=[]
    for U in [0,5,7]:
        base=F(1,70); rat=F(0); logpart=F(0); rational=F(0)
        for j in range(1,2*n+2):
            if j>1:
                factor=F(2*j-3,2*A*(j-1))
                rat=rat*factor+F(U,2*A*(j-1)*(A-U*U)**(j-1))
                base*=factor
            c=coeff[2*n+1-j]
            logpart+=c*base
            rational+=c*rat
        for j in range(n):
            rational+=coeff[2*n+1+j]*sum(F(comb(j,h)*A**(j-h)*(-1)**h*U**(2*h+1),2*h+1) for h in range(j+1))
        Q.append((logpart,rational))
    assert Q[0][0]==Q[1][0]==Q[2][0] and not Q[0][1]
    L=70*2**n*lcm(*range(1,2*n+1))
    return tuple(v*L for v in [Q[0][0],Q[1][1],Q[2][1]-Q[1][1]]),L

def gauss(n,a,b):
    """Generate Gauss-Legendre roots in Decimal by rational-sign bisection."""
    def leg(x):
        p,q=D(1),x
        for k in range(2,n+1):p,q=q,((2*k-1)*x*q-(k-1)*p)/k
        return q,n*(p-x*q)/(1-x*x)
    a,b=D(a),D(b)
    pts=[D(j)/(n*n) for j in range(0,n*n)]+[D(1)-D('1e-90')]
    roots=[]
    for x,y in zip(pts,pts[1:]):
        fx=leg(x)[0]
        if fx*leg(y)[0]>=0:continue
        for _ in range(230):
            mid=(x+y)/2
            if leg(mid)[0]*fx<0:y=mid
            else:x=mid
        roots.append((x+y)/2)
    assert len(roots)==n//2
    total=D(0)
    for root in roots:
        wt=2/((1-root**2)*leg(root)[1]**2)
        for x in (root,-root):
            u=(a+b+(b-a)*x)/2
            t=u*u
            total+=wt*t*(t-25)*(t-49)/(1225-t)**3
    return total*(b-a)/2

def main():
    derivative_audit()
    for n in (1,3,5):
        values,L=scaled_integrals(n)
        assert all(x.denominator==1 for x in values)
        triple=[v.numerator for v in values]
        common=gcd(*triple)
        assert common=={1:1,3:1,5:112}[n]
        assert all(F(v,common).denominator==1 for v in triple)
        print('n',n,'integer log and rational coefficients',triple,'maximal common divisor',common)
        if n==1:
            with localcontext() as ctx:
                ctx.prec=100
                for a,b,t in [(0,5,D(4)/3),(5,7,D(9)/8)]:
                    exactform=(D(triple[0])*t.ln()+D(triple[1 if a==0 else 2]))/L
                    error=abs(gauss(32,a,b)-exactform)
                    assert error<D('1e-58')
            print('Independent n=1 Gauss-Legendre quadrature absolute error below 1e-58 on both intervals.')
    for n in (31,51,101,193):
        v,L=scaled_integrals(n)
        assert all(x.denominator==1 for x in v)
        print('symmetric common divisor at n =',n,':',gcd(*(x.numerator for x in v)))
if __name__=='__main__':main()
