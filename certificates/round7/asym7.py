"""Round 7. Finite-support entropy ceilings and exact rational verification of the power-slab thresholds.

Only fractions and integer arithmetic are used to decide inequalities. Decimal
displays are illustrative and play no part in the certificate.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb

def log_unit(x, terms=28):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    zz = z*z
    term = z
    total = Q(0)
    for k in range(terms):
        total += term/(2*k+1)
        term *= zz
    return 2*total, 2*(total+term/((2*terms+1)*(1-zz)))

LN2 = log_unit(Q(2))
def log2_bounds(x):
    e = x.numerator.bit_length()-x.denominator.bit_length()
    reduced = x/Q(2)**e
    if reduced<1:
        e -= 1
        reduced *= 2
    lo, hi = log_unit(reduced)
    return e + lo/LN2[1], e + hi/LN2[0]

def scaled(x): return Q(x,100000)
def gibbs(n,t):
    # Odd support coefficients, W in [(1-n)/2,(1+n)/2]; second moment about 1/2 at most n/4.
    z = 2*sum(t**(a*a) for a in range(1,n+1,2))
    return log2_bounds(z / t**n)
def exact_controls():
    rng=range(6)
    # Independent worst periodic binary field on a torus of length 6, all 64 masks.
    # Rank, first pair, and four-point square each have independent positions and offsets.
    # The last mixed-difference law is computed for two independent cyclic shifts.
    counts=0
    for mask in product((0,1), repeat=6):
        r0=[sum(i==v for i in mask) for v in (0,1)]
        r1=[0]*3; r2=[0]*5
        for j,a in product(rng, repeat=2):
            r1[1+mask[(j+a)%6]-mask[j]]+=1
            for b in rng:
                r2[2+mask[(j+a+b)%6]-mask[(j+a)%6]-mask[(j+b)%6]+mask[j]]+=1
        law=[0]*8
        for i,j,k in product(range(2),range(3),range(5)):
            law[i+j+k]+=r0[i]*r1[j]*r2[k]
        # law[i] corresponds to W=i-3, so 2W-1=2i-7.
        assert sum(n*(2*i-7)**2 for i,n in enumerate(law)) <= 7*sum(law)
        counts+=1
    return counts

def main():
    t=[None,scaled(50000),scaled(87169),scaled(93265),scaled(96232),scaled(98020)]
    n=[0,1,3,7,13,25]
    upper=[None,Q(1),Q('1.811278126'),Q('2.447753933'),Q('2.897193197'),Q('3.369023444')]
    for i in range(2,6):
        lo,hi = gibbs(n[i],t[i])
        assert hi<upper[i] and hi-lo < Q(1,10**20)
    theta_lo,theta_hi=log2_bounds(Q(3))
    print("Gibbs caps (r, signed terms, t, certified H ceiling)")
    for r in range(1,6): print(r,n[r],t[r],upper[r])
    beta,gamma=Q('0.42685'),Q('1.2768')
    Hmax=Q('5.116201')
    critical=[]
    print("integer beta / denominator gamma bounds, evaluated with upper entropy/lower log_2(3)")
    for r in range(1,4):
        crossover=1+r*upper[r+1]/upper[r]
        assert r+1<=crossover<=r+2
        b=r*theta_lo/(upper[r]*crossover)
        g=3*r*theta_lo/upper[r]-crossover
        assert b>beta and g>gamma
        critical.append((b,g))
        print(f"{r}->{r+1} height {float(crossover):.10f} beta {float(b):.10f} gamma {float(g):.10f}")
    top_b=4*theta_lo/(upper[4]*Hmax)
    top_g=12*theta_lo/upper[4]-Hmax
    critical.append((top_b,top_g))
    assert top_b>beta and top_g>gamma
    print(f"top height {float(Hmax):.6f} beta {float(top_b):.10f} gamma {float(top_g):.10f}")
    assert min(range(4),key=lambda i:critical[i][0])==2
    assert min(range(4),key=lambda i:critical[i][1])==2
    assert 3*theta_lo>gamma # outside K<2M candidate strip, x_max<=4
    assert all(3*theta_lo>upper[i] for i in range(2,6)) # increasing gamma branch on crossover slabs
    assert upper[2]<theta_lo*2
    print("rounded certified targets: beta =",beta,"gamma =",gamma)
    print("independent cyclic Gibbs second-moment controls (every mask of length 6):",exact_controls())

if __name__=="__main__":
    main()
