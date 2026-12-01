"""Independent partial-rank-fiber and finite-slab audits on exact perturbed curves."""
from collections import Counter
from itertools import permutations, product, combinations
from math import prod
from fractions import Fraction as Q
from random import Random


def base_interval(M,bits):
    """Via pure bisection with exact comparison to powers; independent of other scripts."""
    den=1<<bits
    low,high=den//2,den
    bound=1<<(M*bits-1)
    while high-low>1:
        y=(low+high)//2
        if y**M>bound: high=y
        else: low=y
    return low,high,den


def op(s):
    """Uncompressed multiset sum over the hypercube, including repeated indices."""
    out=[]
    for choice in product(range(2),repeat=len(s)):
        out.append((sum(t[c] for t,c in zip(s,choice)),(-1)**sum(choice)))
    return out


def partial(M,X,D,shifts,phi,ranknoise):
    r=len(shifts);n=M-(r-1)*(D-1)
    total=0; peak=0
    lo,hi,den=phi
    e=[X*lo**j//den**j+ranknoise(j) for j in range(M)]
    assert all(2*abs(noise)<=M-4 for noise in map(ranknoise,range(M)))
    assert all(X*(hi**j-lo**j)<den**j for j in range(M))
    ks=[op(s) for s in shifts]
    levels=[[sum(c*e[j+h] for h,c in k) for j in range(n)] for k in ks]
    # Analytic bound for an aggregate: after determining previous ranks,
    # |residual - y_model(m,J)| <= 2^r M + 2X(D/M)^(m+1) when M>=2D.
    # Neighbor jumps of y_model >= X * product spacings /(2^(m+2) M^(m+1)).
    suffix={0:1}
    for m in reversed(range(r)):
        dprod=prod(abs(u-v) for u,v in shifts[m])
        A=(1<<(m+2))*M**(m+1)
        assert dprod>0
        err=(1<<r)*M + (2*Q(X)*Q(D,M)**(m+1) if m<r-1 else 0)
        cap=min(n,1+(2*err*A//(X*dprod)))
        # count possibilities for this center alone, BEFORE looking at each later coordinate
        fans=Counter()
        allvals=Counter()
        for a in levels[m]:
            for b,c in suffix.items():
                fans[a+b]+=1
                allvals[a+b]+=c
        assert max(fans.values())<=cap
        assert max(allvals.values())<=cap*max(suffix.values())
        if cap<n: total+=1
        peak=max(peak,max(fans.values()))
        suffix=allvals
    return total,peak


def interpolation():
    rng=Random(7722)
    M,D=37,4
    phi=base_interval(M,96); peak=0; bounds=0; runs=0
    for r in (2,3,4):
        # Includes several heights on either side of the partial-order thresholds.
        heights=[M*M, M**3, M**4//5, M**4, M**5//5, M**6]
        for mode in range(3):
            shifts=[]
            for m in range(r):
                if mode==0: shifts.append([(0,1)]*m)
                elif mode==1 and m==3: shifts.append(list(combinations((2,0,3),2)))
                else: shifts.append([tuple(rng.sample(range(D),2)) for _ in range(m)])
            for X in heights:
                for func in (lambda j:(-1)**j*(M//2-2), lambda j:(j*17)%(M-4)-M//2+2):
                    a,v=partial(M,X,D,shifts,phi,func)
                    bounds+=a; peak=max(peak,v); runs+=1
    print(f"Partial peeling: {runs} height/kernel/hostile-curve cases, {bounds} subtrivial conditional caps; largest actual single-level ambiguity {peak}.")


def spacing():
    trials=0
    for D in range(2,56):
        for h in range(1,7):
            pairs=list(permutations(range(D),2))
            tail=sum(abs(u-v)*(1<<h)<D for u,v in pairs)
            assert (tail << (h-1))<=len(pairs)
            trials+=1
    print("Mean-fiber spacing tails:",trials,"exact two-coordinate distributions.")


if __name__=="__main__":
    interpolation();spacing()

def minimal_stencil_check():
    # At primitive fifth roots, two cosine pairs sum to -1/2 whenever the
    # residue t is nonzero (the four nontrivial powers sum to -1).
    powers = []
    for u,v in product(range(5),repeat=2):
        a,b,c,d=5*u,5*v,3*u+4*v,-4*u+3*v
        plus=(a,-a,b,-b);minus=(c,-c,d,-d)
        assert all(sum(x**m for x in plus)==sum(x**m for x in minus) for m in range(4))
        residues=Counter(x%5 for x in plus)
        residues.subtract(x%5 for x in minus)
        signed=[residues[j] for j in range(5)]
        # 1+z+...+z^4=0, so the multiplier at primitive z is an integer.
        assert len(set(signed[1:]))==1
        powers.append((signed[0]-signed[1])**2)
    assert sum(powers)==20*len(powers)
    print("Four-order eight-term stencil: exact mean squared response at the prime-five resonance = 20.")

if __name__=="__main__": minimal_stencil_check()
