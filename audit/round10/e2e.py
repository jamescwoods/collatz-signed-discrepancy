# End-to-end test of the defect-counting chain on real rational 3x+1 cycles with g = 1 (binary and ternary marks), and controls.
import random, math
from fractions import Fraction as Fr
from itertools import combinations
from math import gcd
import mpmath as mp
mp.mp.dps = 30
rng = random.Random(2026)
def Z_dp(caps, d, t):
    z = [1.0 if e == 0 else (t if e <= caps[0] else 0.0) for e in range(3)]
    for j in range(1, len(caps)):
        dj = d[j-1]
        z = [0.0 if e2 > caps[j] else (t if e2 else 1.0)*sum(z[e1] for e1 in range(3) if dj + e2 - e1 >= 1) for e2 in range(3)]
    return sum(z)
def make(m, k, S):
    """random legal mark field on the rotation by -k mod m with e <= min(2, floor(S - i/m)), e = 0 at rank 0"""
    ranks = [(-j*k) % m for j in range(m)]
    dbase = [(k + ranks[(j+1) % m] - ranks[j])//m for j in range(m)]
    cap = [0 if ranks[j] == 0 else min(2, int(S - Fr(ranks[j], m))) for j in range(m)]
    for _ in range(500):
        e = [rng.choice([0, 0, 1, 2]) if cap[j] >= 2 else (rng.choice([0, 0, 1]) if cap[j] == 1 else 0) for j in range(m)]
        for sweep in range(4):
            for j in range(m-1, -1, -1):
                if dbase[j] + e[(j+1) % m] - e[j] < 1: e[j] = max(0, e[j] - 1)
        w = [dbase[j] + e[(j+1) % m] - e[j] for j in range(m)]
        if min(w) >= 1 and sum(w) == k and any(e): return w, e, ranks, dbase, cap
    return None
def orbit(w):
    M = len(w); K = sum(w); Dn = 2**K - 3**M; C = 0; Kj = 0
    for d in w: C = 3*C + (1 << Kj); Kj += d
    x = Fr(C, Dn); xs = [x]
    for d in w[:-1]: xs.append((3*xs[-1] + 1)/2**d)
    assert (3*xs[-1] + 1)/2**w[-1] == x and len(set(xs)) == M
    return xs
stats = dict(cycles=0, gibbs=0, recover=0, ternary=0)
worst_gibbs = 1e9; worst_budget = 1e9
for trial in range(600):
    m, k = rng.choice([(17, 27), (22, 35), (29, 46), (41, 65), (53, 85), (70, 111), (94, 149)])
    S = rng.choice([Fr('1.43'), Fr('1.7'), Fr(2), Fr('2.3'), Fr('2.75'), Fr('2.999')])
    built = make(m, k, S)
    if built is None: continue
    w, e, ranks, dbase, cap = built
    xs = orbit(w); b = xs[0].denominator; M = m
    # actual heights reproduce the intended marks and the declared span bound
    pre = [0]
    for d in w: pre.append(pre[-1] + d)
    h = [m*pre[j] - j*k for j in range(M)]
    assert min(h) == 0 and [x//m for x in h] == e and [x % m for x in h] == ranks and Fr(max(h), m) <= S
    stats['cycles'] += 1; stats['ternary'] += (max(e) == 2)
    alpha = sum(1 for x in e if x)/M
    numer = [x.numerator for x in xs]
    for N in sorted({2, 5, 9, max(2, math.ceil(math.log(max(numer)/2, 3)) + 2)}):
        # cells: the environment (clocks over N-1 steps, alphabet ceilings over N positions) seen from each start
        env = lambda j: (tuple(dbase[(j+i) % M] for i in range(N-1)), tuple(cap[(j+i) % M] for i in range(N)))
        groups = {}
        for j in range(M):
            groups.setdefault(env(j), []).append(tuple(e[(j+i) % M] for i in range(N)))
        # the environment classes are at most 2(N+1) (when N is short enough for the rank picture to make sense)
        H = 0.0
        for words in groups.values():
            cnt = {}
            for wd in words: cnt[wd] = cnt.get(wd, 0) + 1
            n = len(words)
            H += (n/M)*(-sum((c/n)*math.log2(c/n) for c in cnt.values()))
        for t in (0.1, 0.25, 0.5):
            f = sum(len(words)/M*math.log2(Z_dp(list(cp), list(ds), t)) for (ds, cp), words in groups.items())
            gap = f + N*alpha*math.log2(1/t) - H
            worst_gibbs = min(worst_gibbs, gap); stats['gibbs'] += 1
            assert gap > -1e-9, (m, k, S, N, t, gap)
        if 2*3**(N-1) > max(numer):
            # a cell and N marks fix N-1 valuations, hence the endpoint: all (cell, word) pairs distinct
            assert all(len(set(words)) == len(words) for words in groups.values())
            bud = math.log2(len(groups)) + H - math.log2(M)
            worst_budget = min(worst_budget, bud); stats['recover'] += 1
            assert bud > -1e-9
            if N < M//2: assert len(groups) <= 2*(N+1), (len(groups), N, m)
print(stats)
print("min over all cases of [f_m(N) + N alpha log2(1/t) - H(marks|cell)] = %.4f (>= 0) ; min of [log2(cells) + H - log2 M] = %.4f (>= 0)" % (worst_gibbs, worst_budget))
# ---- controls: -17, and the count of positive rational rows with 2 < span < 3 ----
def word_from(q, x):
    den, y = x.denominator, x.numerator; first = y; w = []
    while True:
        z = q*y + den; v = (z & -z).bit_length() - 1; w.append(v); y = z >> v
        if y == first: return w
def marks(w):
    M = len(w); K = sum(w); g = gcd(M, K); m, k = M//g, K//g; pre = [0]
    for d in w: pre.append(pre[-1] + d)
    h = [m*pre[j] - j*k for j in range(M)]; lo = min(h)
    return Fr(max(h) - lo, m), [(x - lo)//m for x in h], g
for q, x in ((3, Fr(-17)), (3, Fr(19, 5)), (3, Fr(23, 5)), (3, Fr(2471, 295)), (3, Fr(3293, 1201)), (5, Fr(17)), (5, Fr(13)), (3, Fr(233, 101))):
    w = word_from(q, x); sp, e, g = marks(w)
    print("   q=%d start %-9s M=%d g=%d span=%-5s alpha=%-4s marks=%s" % (q, x, len(w), g, sp, Fr(sum(1 for v in e if v), len(w)), "".join(map(str, e))))
cnt = {}
for q in (3, 5):
    for M in range(2, 9):
        first = (q**M).bit_length()
        for K in range(first, first + 3):
            for cuts in combinations(range(1, K), M-1):
                v = (0,) + cuts + (K,)
                w = tuple(y - x for x, y in zip(v, v[1:]))
                if any(w[j:] + w[:j] <= w for j in range(1, M)): continue      # one representative per primitive necklace
                hh = [M*v[j] - j*K for j in range(M)]
                if not 2*M < max(hh) - min(hh) < 3*M: continue
                g = gcd(M, K); cnt[(q, g > 1)] = cnt.get((q, g > 1), 0) + 1
print("positive primitive rows with 2 < span < 3 (q, g>1): %s  total %d" % (sorted(cnt.items()), sum(cnt.values())))
