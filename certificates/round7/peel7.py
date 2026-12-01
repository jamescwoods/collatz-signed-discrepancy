"""Exact, dependency-free checks of hierarchical rank differences and Vandermonde compression."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, prod
import random


def multiply_shifts(shifts):
    """Coefficients of the product of (z^v-z^u), retaining all cancellations."""
    out = {0: 1}
    for u,v in shifts:
        nxt = Counter()
        for j,c in out.items():
            nxt[j+v] += c
            nxt[j+u] -= c
        out = {j:c for j,c in nxt.items() if c}
    return out


def apply_kernel(f,kernel,j):
    return sum(c*f[j+h] for h,c in kernel.items())


def lower_dyadic_root(M, bits):
    """Exact integer floor(2^bits 2^(-1/M))."""
    target = 1 << (bits*M-1)
    lo,hi = 1 << (bits-1), 1<<bits
    while hi-lo>1:
        t = (lo+hi)//2
        if t**M<=target:
            lo=t
        else:
            hi=t
    assert lo**M<=target<(lo+1)**M
    return lo


def spectrum_proof(t):
    """Vandermonde vs signed monomials, including coinciding subset sums."""
    assignments=(tuple(range(t)),tuple(2*i for i in range(t)),tuple(reversed(range(t))))
    for shifts in assignments:
        kernel=multiply_shifts(list(combinations(shifts,2)))
        det=Counter()
        for pi in permutations(range(t)):
            inversions=sum(x>y for j,x in enumerate(pi) for y in pi[j+1:])
            det[sum(u*v for u,v in zip(shifts,pi))]+=(-1)**inversions
        assert kernel=={j:c for j,c in det.items() if c}


def diff_checks():
    M,D=127,8
    random_bits=random.Random(701993)
    checks=0
    floorq=1<<245
    c=lower_dyadic_root(M,245)
    # exact interval proof for 1/(2M)<=1-a<1/M (a=2^(-1/M)).
    assert 2*M*(floorq-c-1)>=floorq and M*(floorq-c)<=floorq
    target_rows=[]
    for r in range(1,14):
        X=(1<<(2*r+1))*M**(r+1)
        assert X*M<floorq//32   # total error from using lower endpoint in every rank.
        # The down-rounded geometric curve differs from the true one by <1+1/32.
        vals=[(X*c**i)//(floorq**i) for i in range(M)]
        errors=(tuple((1 if i%2 else -1)*(M//2-2) for i in range(M)),
                tuple(random_bits.randrange(-M//2+2,M//2-1) for _ in range(M)),
                tuple(0 for _ in range(M)))
        ntests=0
        for e in errors:
            f=[x+y for x,y in zip(vals,e)]
            assert 2*(max(map(abs,e))+1+Q(1,32))<=M
            for m in range(r):
                group=[]
                res=m
                while res:
                    t=max(t for t in range(2,7) if t*(t-1)//2<=res)
                    group+=list(combinations(range(t),2))
                    res-=t*(t-1)//2
                square=[]
                residual=m
                if m>=4:
                    t=3 if m>=9 else 2
                    raw=signed_factors(tuple((-1)**i*(i+1) for i in range(t)))
                    square.extend((u-min(u,v),v-min(u,v)) for u,v in raw)
                    residual-=t*t
                square+= [(0,1)]*residual
                mixes=[square,[(0,1)]*m,[(i%2,1-i%2) for i in range(m)],group,
                       [tuple(random_bits.sample(range(D),2)) for _ in range(m)]]
                for shifts in mixes:
                    ker=multiply_shifts(shifts)
                    assert ker and max(ker)<=m*(D-1)
                    orient=-prod(-1 if v>u else 1 for u,v in shifts)
                    ys=[apply_kernel(f,ker,i) for i in range(M-m*(D-1))]
                    if m:
                        assert all(abs(y)*M**m<=2*X*D**m for y in ys)
                    assert all((b-a)*orient*(1<<(m+3))*M**(m+1)>=X
                               for a,b in zip(ys,ys[1:]))
                    ntests+=len(ys)-1
        target_rows.append(ntests);checks+=ntests
    print("Strict signed mixed-difference and size tests by r=1..13:",*target_rows)
    print("Checked",checks,"adjacent differences on exact enclosed hostile curves.")


def exact_fibers():
    # At small levels enumerate the whole scalar fiber for a shared list of base ranks.
    M,D=17,3
    c=lower_dyadic_root(M,112);den=1<<112
    for r in range(2,6):
        X=(1<<(2*r+1))*M**(r+1)
        f=[(X*c**i)//den**i+(-1)**i*5 for i in range(M)]
        n=M-(r-1)*(D-1)
        kernels=[multiply_shifts([(0,1)]*m) for m in range(r)]
        levels=[[apply_kernel(f,k,j) for j in range(n)] for k in kernels]
        assert len(set(levels[-1]))==n
        vals=Counter(map(sum,product(*levels)))
        fib=prod(1+(1<<(m+6))*D**(m+1) for m in range(r-1))
        assert max(vals.values())<=fib
    print("Exhaustive small fibers: orders 2..5, including coincident subset offsets.")


def falling(d,t):
    return prod(range(d-t+1,d+1))


def signed_factors(us):
    factors=[(-u,u) for u in us]
    for u,v in combinations(us,2):
        factors.extend([(u,v),(-u-v,0)])
    return factors


def signed_block_checks():
    D=11
    checks=0
    for t in (1,2,3):
        n=t*(t+1)*(D-1)+19
        shift=t*(t+1)*(D-1)//2
        rng=random.Random(101*t)
        family=[[j%2 for j in range(n)], [int(j%3==1) for j in range(n)],
                [int(j<n//2) for j in range(n)], [rng.randrange(2) for j in range(n)]]
        sums=[0]*len(family)
        mass=0
        for pos in combinations(range(1,D),t):
            # Averaged squared response is invariant under all sign changes and permutations
            # of U. Conditional probability is proportional to the triangular weight.
            us=tuple((-1)**j*u for j,u in enumerate(pos))
            ker=multiply_shifts(signed_factors(us))
            ker={j+shift:c for j,c in ker.items()}
            det=Counter()
            for p in permutations(range(1,t+1)):
                inv=sum(x>y for j,x in enumerate(p) for y in p[j+1:])
                for ss in product((-1,1),repeat=t):
                    j=shift+sum(s*p_j*u for s,p_j,u in zip(ss,p,us))
                    det[j]+=(-1)**inv*prod(ss)
            assert ker=={j:c for j,c in det.items() if c}
            assert len(ker)<=2**t*factorial(t)
            weight=prod(2*(D-u) for u in pos)*factorial(t)
            mass+=weight
            for k,f in enumerate(family):
                vals=[n*x-sum(f) for x in f]
                sums[k]+=weight*sum(apply_kernel(vals,ker,j)**2 for j in range(19))
        assert mass*D>=D**(2*t)*(D-t*t)
        for k,f in enumerate(family):
            centered=sum((n*x-sum(f))**2 for x in f)
            assert sums[k]*(D-t*t)<=mass*2**t*factorial(t)*D*centered
            checks+=1
    print("Signed determinant factorizations and exact finite-interval checks for orders 1,4,9:",checks)


def coefficient_table(D,top):
    out=[(Q(1),())]
    for m in range(1,top+1):
        opts=[]
        for t in range(2,D+1):
            k=t*(t-1)//2
            if k>m:break
            cost=Q(factorial(t)*D**t,falling(D,t))
            opts.append((out[m-k][0]*cost,out[m-k][1]+(t,)))
        out.append(min(opts))
    return out


def gmul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c


def gpow(x,h):
    a=(1,0)
    for _ in range(h): a=gmul(a,x)
    return a


def gram_energy(D,t):
    # z=(3+4i)/5, rational unit circle point; A_{ij}=z^{j U_i}.
    # Common integer scaling 5^((D-1)(t-1)) on each entry.
    W=(D-1)*(t-1)
    z=[tuple(n*5**(W-h) for n in gpow((3,4),h)) for h in range(W+1)]
    G=[]
    for i in range(t):
        line=[]
        for j in range(t):
            pairs=[gmul((z[i*u][0],-z[i*u][1]),z[j*u]) for u in range(D)]
            line.append(tuple(map(sum,zip(*pairs))))
        G.append(line)
    def det(matrix):
        val=[0,0]
        for p in permutations(range(t)):
            inv=sum(x>y for j,x in enumerate(p) for y in p[j+1:])
            pair=(1,0)
            for j in range(t): pair=gmul(pair,matrix[j][p[j]])
            val[0]+=(-1)**inv*pair[0];val[1]+=(-1)**inv*pair[1]
        return tuple(val)
    g,imag=det(G)
    assert imag==0 and 0<=g<=D**t*5**(2*W*t)
    total=0
    for us in combinations(range(D),t):
        a,b=det([[z[j*u] for j in range(t)] for u in us])
        total+=a*a+b*b
    assert total==g  # finite Cauchy–Binet, iid tuples include each set t! times.


def interval_test():
    # Direct expansion of averaged autocorrelations of complete blocks. With a whole t-block
    # a swap of two labels changes only the sign. Thus its square is symmetric in the labels.
    # Averaging over the unordered subsets is exact for the second moment.
    D=7; N=61; rng=random.Random(732)
    tests=0
    functions=[
        [j%2 for j in range(N)], [int(j%3==0) for j in range(N)],
        [int(j<N//2) for j in range(N)], [rng.randrange(2) for j in range(N)],
        [0]*N, [1]*N, [int(j%13 in (0,1,2,4,8)) for j in range(N)]
    ]
    for t in range(2,6):
        k=t*(t-1)//2
        if k*(D-1)>=N:continue
        kernels=[multiply_shifts(combinations(us,2)) for us in combinations(range(D),t)]
        for f in functions:
            vals=[N*x-sum(f) for x in f]
            total=sum(apply_kernel(vals,ker,j)**2 for ker in kernels
                      for j in range(N-k*(D-1)))
            # zero-pad centered inputs to all of Z; omitting exterior output can only decrease
            # the sum of squares. All integer operations.
            assert total*falling(D,t)<=len(kernels)*factorial(t)*D**t*sum(x*x for x in vals)
            tests+=1
    print("Direct exact trimmed-interval Vandermonde variance checks:",tests)


if __name__=="__main__":
    for t in range(2,6):
        spectrum_proof(t);gram_energy(7,t)
    print("Exact signed determinant polynomials and Gaussian-integer Gram tests: t=2..5.")
    diff_checks();exact_fibers();interval_test();signed_block_checks()
    # Newton bound for all integer test stencils to order 3 and jitter ceiling @ r=13.
    nontrivial=0
    for coeff in product(range(-2,3),repeat=6):
        if not any(coeff) or sum(coeff): continue
        m=1
        while sum((j**m)*x for j,x in enumerate(coeff))==0:
            m+=1
        assert sum(abs(x) for x in coeff)>=2*m
        assert sum(x*x for x in coeff)>=2*m
        nontrivial+=1
    # h>=1/2 log2(16(157/4+1/12))> 9/2; 13log2(3)/(14.3h)<1/3.
    assert 16*(Q(157,4)+Q(1,12))>2**9
    assert 3*13*Q(8,5)<Q(143,10)*Q(9,2)
    assert 3**5<2**8
    print("Nonzero sum-zero integer shift polynomials in coefficient-box check:",nontrivial)
    # Test all relevant r and both candidate thresholds via rational-power comparisons.
    theta_hi=Q(8,5)
    rows=0
    for p,beta in [(Q(143,10),Q(1,3)), (Q(25,2),Q(1,3)), (Q(4),Q(1,2))]:
        for r in range(1,15):
            dim=min(r,p-1)
            threshold=dim*theta_hi/(p*beta)
            if r==1:
                assert threshold<1
            elif r==2:
                # Includes known stronger 1+H2(1/4)>8/5: 8/5 <3-(3/4)log2(3)
                assert Q(3)-Q(3,4)*theta_hi>Q(8,5)
                assert threshold<=Q(8,5)
            else:
                s=1+r*(r-1)
                A=16*(Q(s,4)+Q(1,12))
                n,d=(2*threshold).as_integer_ratio()
                assert A.numerator**d>2**n*A.denominator**d
            rows+=1
    print("Jitter/fiber nonattainment comparisons at p=143/10,25/2,4; through saturating r=14:", rows)
    # A single permitted height witnessing the same wall even under p_max=11.
    th=Q(317,200); p=Q(207,20)
    assert 3**200<2**317
    # Machin identity and alternating atan/canonical exp series.
    pi_lo=4*(4*(Q(1,5)-Q(1,3*5**3))-Q(1,239))
    e_lo=sum(Q(1,factorial(k)) for k in range(6))
    assert 2*pi_lo*e_lo>17
    for r in range(1,15):
        lim=3*min(r,p-1)*th/p
        if r<=2:
            assert lim<1
        else:
            n,d=(2*lim).as_integer_ratio()
            y=17*(Q(1+r*(r-1),4)+Q(1,12))
            assert y.numerator**d>2**n*y.denominator**d
    print("4/3 nonattainment at a height under 11: p=207/20, all 14 rational tests.")
    T=coefficient_table(256,12)
    print("Optimal triangular group sizes D=256, m=0..12:",[p for _,p in T])
