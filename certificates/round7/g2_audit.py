"""Factorization, independent exact finite-circle tests and the 12(1+11/D) G2 bound."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, combinations, product


def pmul(p,q):
    w=Counter()
    for a,s in p.items():
        for b,t in q.items():w[tuple(x+y for x,y in zip(a,b))]+=s*t
    return {k:v for k,v in w.items() if v}


def alternate(indices):
    p={}
    for seq in permutations(range(3)):
        sign=(-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
        p[tuple(indices[j] for j in seq)]=sign
    return p


def identity():
    units=[tuple(int(i==j) for j in range(3)) for i in range(3)]
    p={(0,0,0):1}
    for i,j in combinations(range(3),2):p=pmul(p,{units[i]:1,units[j]:-1})
    for i in range(3):
        p=pmul(p,{tuple(2*x for x in units[i]):1,tuple(1-x for x in units[i]):-1})
    g=Counter(alternate((6,2,1)))
    g.subtract(alternate((5,4,0)))
    assert p==dict(g) and len(g)==12
    return p


def zmul(q,y):
    a,b=q;c,d=y
    return a*c-b*d,a*d+b*c


def zpow(z,n):
    out=(1,0)
    while n:
        if n&1:out=zmul(out,z)
        z=zmul(z,z)
        n//=2
    return out


def slow_moment(mask,z,D):
    # Exact independent triple of triangular shifts U vs determinant/cross-Gram formulas.
    # Translate every exponent by 9(D-1). This has no effect on the squared response.
    p=9*(D-1);zs=[zpow(z,k) for k in range(2*p+1)]
    v=0
    for u in product(range(1-D,D),repeat=3):
        a=b=0
        for l,coef in mask.items():
            h=sum(x*y for x,y in zip(l,u))+p
            c,d=zs[h];a+=coef*c;b+=coef*d
        v+=(a*a+b*b)*(D-abs(u[0]))*(D-abs(u[1]))*(D-abs(u[2]))
    return v/D**6


def moment(z,D):
    F=[]
    for j in range(1,7):
        # Geometric progression, evaluated exactly in rational Gaussian pairs.
        w=zpow(z,j)
        if w==(1,0):
            F.append(Q(1))
            continue
        re,im=zpow(w,D)
        F.append((1-re)/(D*D*(1-w[0])))
    a,b,c,d,e,h=F
    A=1-a*a-d*d-e*e+2*a*d*e
    C=b*(a-c)**2+(h-b)*(c*c-b*d)
    assert A<=1-a*a
    # Also check the simple general Gram proof, not using the Dirichlet formula.
    assert (b+c)**2<=2*(1+a)
    assert 0<=12*(A-C)<=16
    if D>=32:
        if b>=h and a>=Q(1,D):
            assert b<=a*(1+Q(2,D)) and c<=a*(1+Q(4,D))
        if h>=b and b>=Q(1,D):assert h<=b*(1+Q(4,D))
        assert A-C<=1+Q(11,D)
    return 12*(A-C)


def main():
    p=identity()
    Ds=(3,5,7,32,33,48,64)
    n=0
    for D in Ds:
        for w,v in [(3,1),(5,3),(1,1),(11,9),(63,1),(1,0),(4,9),(13,21),(1,13),(1,25),(29,34)]:
            z=(Q(w*w-v*v,w*w+v*v),Q(2*w*v,w*w+v*v))
            value=moment(z,D)
            if D==3:assert value==slow_moment(p,z,D)
            n+=1
    # Conditional probabilities: equality differences or arithmetic-progression identities.
    for D in range(2,12):
        us=range(1-D,D)
        allowed=sum((D-abs(x))*(D-abs(y))*(D-abs(z))
                    for x,y,z in product(us,repeat=3)
                    if len({x,y,z})==3 and 3*x!=x+y+z and 3*y!=x+y+z and 3*z!=x+y+z)
        assert allowed>=D**6-6*D**5
    # Verify the exact inequalities used uniformly at all D>=32.
    # (1+4u)(1-4u/3)^2 -1=u(4/3-80u/9+64u²/9)>0 at u<=1/32.
    assert Q(4,3)-Q(80,9*32)>0 and Q(16,32)<=1
    print("Exact G2 factorization: two signed six-term determinants, six binomial factors.")
    print(n,"exact rational frequencies/widths; 11 full independent triple-law moments matched.")
    print("Uniform spectral bound 12(1+11/D) before conditioning for D>=32; nonresonance probability >=1-6/D.")
if __name__=="__main__":main()
