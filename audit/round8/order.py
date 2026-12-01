# Independent brute-force test of the order theorem (my own code).
import itertools, sys
from math import gcd
from fractions import Fraction as Fr
from collections import Counter
def necklaces(M, maxlet):
    for w in itertools.product(range(1, maxlet + 1), repeat=M):
        if any(w[i:] + w[:i] < w for i in range(1, M)): continue
        if any(M % t == 0 and w == w[:t]*(M//t) for t in range(1, M)): continue
        yield w
def analyse(q, w):
    M = len(w); K = sum(w); D = 2**K - q**M
    if D == 0: return None
    C = 0; Kj = 0
    for d in w: C = q*C + (1 << Kj); Kj += d
    x0 = Fr(C, D); b = x0.denominator
    xs = [x0]
    for d in w[:-1]: xs.append((q*xs[-1] + 1)/2**d)
    assert (q*xs[-1] + 1)/2**w[-1] == x0
    assert all(x.denominator == b and x.numerator % 2 != 0 for x in xs) and gcd(b, 2*q) == 1
    assert len(set(xs)) == M
    # the letters must be the true 2-adic valuations
    for x, d in zip(xs, w):
        num = q*x.numerator + b
        assert num % (1 << d) == 0 and (num >> d) % 2 == 1
    g = gcd(M, K); m, k = M//g, K//g
    hts = []; h = 0
    for d in w: hts.append(h); h += m*d - k
    j0 = min(range(M), key=lambda j: hts[j]); base = hts[j0]
    rot = lambda L: L[j0:] + L[:j0]
    hts = [t - base for t in rot(hts)]; xs = rot(xs); w = rot(list(w))
    rank = [t % m for t in hts]; e = [t // m for t in hts]
    assert all(rank[j] == (-j*k) % m for j in range(M))
    Y = [(1 << e[j])*xs[j].numerator for j in range(M)]
    assert len(set(Y)) == M
    for j in range(M):
        jn = (j + 1) % M; d = (k + rank[jn] - rank[j])//m
        assert (Y[jn] << d) == q*Y[j] + b*(1 << e[j]) and w[j] == d + e[jn] - e[j]
    if b == 1: order = 1
    else:
        u = pow(q, m, b)*pow(pow(2, k, b), -1, b) % b
        order = 1; val = u
        while val != 1: val = val*u % b; order += 1
    return dict(M=M, K=K, g=g, m=m, k=k, b=b, D=D, maxe=max(e), order=order, x0=xs[0], span=Fr(max(hts), m), w=tuple(w), e=e, rank=rank)
tot = Counter(); viol = []; beyond = Counter(); beyond_ex = None; ints = []
for q in (3, 5, 7):
    for M in range(1, 10):
        maxlet = 6 if M <= 6 else (5 if M <= 8 else 4)
        for w in necklaces(M, maxlet):
            r = analyse(q, w)
            if r is None: continue
            hyp = 2**r['maxe'] - 1 <= q
            if hyp:
                tot[(q, 'cases')] += 1; tot[(q, 'g>1')] += r['g'] > 1; tot[(q, 'negative')] += r['D'] < 0
                tot[(q, 'top level')] += (2**r['maxe'] - 1 == q)
                if r['order'] != r['g']: viol.append((q, w))
                if r['b'] == 1: ints.append((q, r['w'], str(r['x0']), r['g'], str(r['span'])))
            else:
                beyond[(q, 'cases')] += 1
                if r['order'] != r['g']:
                    beyond[(q, 'order differs')] += 1
                    if beyond_ex is None or len(w) < len(beyond_ex[1]): beyond_ex = (q, w, r['g'], r['order'], r['b'], r['maxe'], str(r['x0']))
for q in (3, 5, 7):
    print("q=%d: %d primitive necklaces within the hypothesis (%d with g > 1, %d negative, %d at the boundary 2^max e - 1 = q); beyond it %d, of which %d have order != g"
          % (q, tot[(q, 'cases')], tot[(q, 'g>1')], tot[(q, 'negative')], tot[(q, 'top level')], beyond[(q, 'cases')], beyond[(q, 'order differs')]))
print("violations of g = ord_b(q^m 2^-k) within the hypothesis:", len(viol))
print("integer cycles met (q, word, start, g, span):", ints)
print("smallest example beyond the hypothesis where the identity fails (q, word, g, order, b, max e, start):", beyond_ex)
r = analyse(3, (2, 2, 2, 1, 2, 1))
print("control 2471/295: start %s, b=%d, (g,m,k)=(%d,%d,%d), span %s, order %d, ranks %s, lifts %s" % (r['x0'], r['b'], r['g'], r['m'], r['k'], r['span'], r['order'], r['rank'], r['e']))
r = analyse(3, (3, 1))
print("control 11/7: start %s, b=%d, g=%d, order %d" % (r['x0'], r['b'], r['g'], r['order']))
