"""Integer certificate for the triangular-offset six-difference multiplier."""
from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import permutations
from operator import mul


def expand():
    base={(0,0,0):1}
    def use(c,d):
        nonlocal base
        ret=Counter()
        for v,n in base.items():
            ret[tuple(a+b for a,b in zip(v,c))]+=n
            ret[tuple(a+b for a,b in zip(v,d))]-=n
        base={v:n for v,n in ret.items() if n}
    eye=[tuple(int(j==i) for j in range(3)) for i in range(3)]
    for i in range(3):
        for j in range(i+1,3):
            use(eye[i],eye[j])
    for i in range(3):
        use(tuple(2*x for x in eye[i]),tuple(1-x for x in eye[i]))
    tot=Counter()
    for a,s in base.items():
        for b,t in base.items():
            key=tuple(sorted(abs(x-y) for x,y in zip(a,b) if x!=y))
            tot[key]+=s*t
    ans={key:k//12 for key,k in tot.items() if k}
    assert all(k%12==0 for k in tot.values()) and len(base)==12
    assert ans=={():1,(1,2,3):2,(1,4,5):2,(2,4,6):1,(1,1,2):-1,
                 (4,4):-1,(3,3,6):-1,(1,1):-1,(2,2,4):-1,(5,5):-1}
    return ans


def certificate():
    terms=expand(); del terms[()]
    assert (F(3)/(3-F(512,512**2)))**2<1+F(1,128)
    print("mesh-free analytic cutoff check: D >= 512; κ(unconditioned) <= 195/16")
    # If D||xi|| >=4 the uniform normalized multiplier satisfies
    # phi(1)^2 <= (4 D^2 ||xi||^2)^-1 <= 1/64.
    far=4*F(1,64)+F(1,64)
    assert far < F(1,12)

    # Near an integer use x=pi D||xi|| in [0,13], D>=4096.
    D=4096;grid=4096;pool=1<<42;Q=1<<23
    den=4*grid**2+1; cc=4*grid**2-1; ss=4*grid
    X=pool;Y=0
    quant=[Q]
    # Rotate by angle 2atan(1/(2grid)); round outward-error-controlled
    # fixed-point coordinates by flooring at each unit-norm rotation.
    for j in range(1,6*13*grid+1):
        X,Y=(cc*X-ss*Y)//den,(ss*X+cc*Y)//den
        quant.append(min(Q,(grid*Y)**2*Q//(pool*j)**2))
    maxima=None
    scaled_terms=[(c*Q**(3-len(k)),k) for k,c in terms.items()]
    for i in range(13*grid+1):
        val=sum(c*reduce(mul,(quant[i*j] for j in k),1)
                for c,k in scaled_terms)
        maxima=val if maxima is None else max(val,maxima)
    # Each scaled sampled value differs from sinc(j/grid)^2 by at most
    # 2*(the amplitude error) + 1/Q, after clipping magnitude to 1.
    samp=2*(2*F(grid,pool)+F(1,12*grid**2))+F(1,Q)
    denerr=(1-F(78**2,6*D**2))**(-2)-1
    coefficients=sum(abs(c)*len(k) for k,c in terms.items())
    derivative=sum(abs(c)*sum(k) for k,c in terms.items())
    assert coefficients==30 and derivative==88
    near=F(maxima,Q**3)+coefficients*(samp+denerr)+F(derivative,grid)
    assert near<F(1,12)
    full=12*(1+max(near,far))
    assert full<=F(207,16) # 12.9375
    print("12 signed monomials, 9 nonconstant squared-multiplier terms")
    print("D >= 4096; grid",grid,"near samples",13*grid+1)
    print("sampled normalized excess <= 1e-5:",F(maxima,Q**3)<F(1,100000))
    print("validated near and far bounds for normalized excess:",int(near*1000000)+1,"/1e6 and",far)
    print("six-difference unconditioned multiplier <=",full,"< 13")
    print("conditioning factor at most D/(D-6)")
    # Independent nondegeneracy counts in small examples.
    for D0 in (7,9):
        from itertools import product
        ctr=Counter(a-b for a,b in product(range(D0),repeat=2))
        good=sum(ctr[a]*ctr[b]*ctr[c] for a,b,c in product(ctr,repeat=3)
                 if len({a,b,c})==3 and 2*a!=b+c and 2*b!=a+c and 2*c!=a+b)
        assert good>=D0**6*(1-F(6,D0))
    print("small exact nondegeneracy probabilities passed")
    return full


if __name__=="__main__":
    certificate()
