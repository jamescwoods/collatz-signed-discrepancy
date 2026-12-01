"""Small exact checks of lap/rank arithmetic and of the denominator order theorem.
No third-party dependencies. Python 3.8 or later.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path


def primitive(w):
    n = len(w)
    return not any(n % t == 0 and w == w[:t] * (n // t)
                   for t in range(1, n))


def normalize(w):
    M, K = len(w), sum(w)
    g = gcd(M, K)
    m, k = M // g, K // g
    h, heights = 0, []
    for d in w:
        heights.append(h)
        h += m*d-k
    assert h == 0
    j = min(range(M), key=heights.__getitem__)
    return w[j:]+w[:j], [(t-heights[j]) for t in heights[j:]+heights[:j]], m, k, g


def cycle(q, w):
    K, M = sum(w), len(w)
    D, C, power = 2**K-q**M, 0, 1
    for d in w:
        C = q*C+power
        power <<= d
    x = Fraction(C, D)
    b, p = x.denominator, x.numerator
    rows = []
    for d in w:
        assert p % 2 == 1 and gcd(p, b) == 1
        rows.append(p)
        assert (q*p+b) % (1 << d) == 0
        p = (q*p+b) >> d
    assert p == rows[0] and len(set(rows)) == M
    return b, rows


def order(q, m, k, b, cap):
    if b == 1:
        return 1
    a = pow(q, m, b) * pow(pow(2, k, b), -1, b) % b
    value = 1
    for n in range(1, cap+1):
        value = value*a % b
        if value == 1:
            return n
    raise AssertionError('order above the cap')


def inspect(q, w, counts):
    w, heights, m, k, g = normalize(w)
    M = len(w)
    b, rows = cycle(q, w)
    ranks = [h % m for h in heights]
    excess = [h // m for h in heights]
    Y = [p * (1 << e) for p, e in zip(rows, excess)]
    assert all(r == -j*k % m for j, r in enumerate(ranks))
    assert len(set(Y)) == M
    assert gcd(2*q, b) == 1
    for j in range(M):
        jp = (j+1) % M
        d = (ranks[jp]-ranks[j]+k)//m
        assert d == w[j] + excess[j] - excess[jp]
        assert (Y[jp] << d) == q*Y[j] + b*(1 << excess[j])
    if 2**max(excess)-1 <= q:
        assert order(q,m,k,b,g) == g
        counts['order'] += 1
        if g>1:
            counts['order noncoprime'] += 1
        if max(excess)==2:
            counts['order level two'] += 1
    sample = {(-j*k)%m : j for j in range(-(m//2), (m+1)//2)}
    assert len(sample)==m
    assert len({rows[j%M] for j in sample.values()})==m
    for i, jj in sample.items():
        j = jj%M
        assert ranks[j]==i
        if rows[0]>0 and max(heights)<=2*m and q==3:
            # |(Y/b) - x0 * 2^(-i/m)| <= m*(2^Span-1)/6 <= m/2.
            # Compare both endpoints of the last inequality exactly by powering.
            A = 2*rows[0]
            L, U = 2*Y[j] - b*m, 2*Y[j]+b*m
            assert U>=0 and (U**m << i) >= A**m
            assert L<=0 or (L**m << i) <= A**m
    if rows[0]>0:
        den = 2**k-q**m
        assert den>0
        assert min(rows)*q*den <= b*m*2**k
        if q==3 and b==1 and M>1:
            assert 3**m < 2**k < 4**m and m>=3
    if max(heights)<2*m:
        # Eligibility is true for each past time, irrespective of phase seams.
        threshold=max(heights)-m
        for t in range(m+2):
            signature=[]
            for i,j in sorted(sample.items()):
                h=(j-t)%M
                assert ranks[h] == (i+t*k)%m
                assert excess[h] in (0,1)
                if excess[h]:
                    assert ranks[h] <= threshold
                signature.append(ranks[h])
            assert len(set(signature))==m
    counts['checked']+=1


def small_checks():
    for q in [3,5]:
        counts=Counter()
        for M in range(2,9):
            for w in product(range(1,5),repeat=M):
                if w!=min(w[j:]+w[:j] for j in range(M)) or not primitive(w):
                    continue
                inspect(q,w,counts)
        print('q =',q,dict(sorted(counts.items())))
    for q,w in [(3,(1,)),(3,(1,2)),(3,(1,1,1,2,1,1,4)),
                (3,(1,1,3)),(3,(1,2,2)),(3,(3,1)),
                (3,(2,2,2,1,2,1)),(5,(1,3,3)),(5,(1,1,5))]:
        counts=Counter()
        inspect(q,w,counts)
        b,p=cycle(q,w)
        _,H,m,k,g=normalize(w)
        print('control',q,w,'x0',Fraction(p[0],b),'g',g,
              'order',order(q,m,k,b,g),'span',Fraction(max(H),m))


def finite_rows():
    # Optional recheck of the published finite arithmetic from Round 7.
    candidates=[Path(__file__).resolve().parent/'cf7.out',
                Path(__file__).resolve().parent.parent/'round7'/'cf7.out']
    src=next((p for p in candidates if p.exists()),None)
    if src is None:
        return
    checked=0
    for line in src.read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        j,u,_,ell,A=line.split(',')
        j,ell=int(j),int(ell)
        beta=Fraction(A)
        a,b=beta.numerator,beta.denominator
        # Extra rank 0 costs <=1/2 bit over the entire block.
        assert 2*(ell+1) <= (1<<j)
        assert (3*(ell+1))**(2*b) << (2*a*(ell+1)+b) < 1 << (2*b*j)
        checked+=1
    print('corrected finite width rows',checked)


if __name__=='__main__':
    small_checks()
    finite_rows()
