# Inequality (6) and the terminal-spacing claim on real noncoprime rational cycles (my own code).
import random, math
from math import gcd, log2
from collections import Counter, defaultdict
from fractions import Fraction as Fr
exec(open('lift.py').read().split("stats = dict(")[0])       # build(), orbit(), multorder()
random.seed(77)
tests = 0; tight = 0.0; pairs = 0; raised0 = 0
for trial in range(120):
    m, k = random.choice([(5, 8), (7, 12), (12, 19), (17, 27), (29, 46), (41, 65)])
    g = random.choice([2, 3, 4, 5]); beta = random.choice([1/3, 0.5, 0.9])
    built = build(m, k, g, beta)
    if built is None: continue
    w, e, rank = built; M = g*m
    xs = orbit(w); b = xs[0].denominator
    span = Fr(max(rank[j] + m*e[j] for j in range(M)), m)
    bet = span - 1
    B = int(bet*m)                                        # floor(beta m)
    assert all(rank[j] <= B for j in range(M) if e[j])    # a raised state has rank <= floor(beta m)
    raised0 += any(e[j] and rank[j] == 0 for j in range(M))
    beta_m = min(Fr(1), Fr(B + 1, m))
    v = k % m
    for ell in (2, 4, 7, 11):
        if ell >= m: continue
        # backward factor ending at terminal time j: letters w[j-ell..j-1]
        fac = [tuple(w[(j - ell + i) % M] for i in range(ell)) for j in range(M)]
        cnt = Counter(fac)
        H = -sum(c/M*log2(c/M) for c in cnt.values())
        bound = log2(3*(ell + 1)) + float(beta_m)*(ell + 1)
        assert H <= bound + 1e-9
        tight = max(tight, H/bound); tests += 1
        # cell structure: base letters and eligibility of the visited ranks depend on terminal rank only;
        # the factor is determined by (cell label, lift bits at the ell+1 visited times)
        seen = {}
        for j in range(M):
            ranks = tuple(rank[(j - i) % M] for i in range(ell + 1))
            label = (tuple(((r_ < v)) for r_ in ranks[1:]), tuple(r_ <= B for r_ in ranks))
            bits = tuple(e[(j - i) % M] for i in range(ell + 1))
            assert seen.setdefault((label, bits), fac[j]) == fac[j]
        labels = {(tuple((rank[(j - i) % M] < v) for i in range(1, ell + 1)), tuple(rank[(j - i) % M] <= B for i in range(ell + 1))) for j in range(M)}
        assert len(labels) <= 3*(ell + 1)
        # equal factors force terminal numerators to differ by a multiple of 2*3^ell
        pos = defaultdict(list)
        for j in range(M): pos[fac[j]].append(j)
        for f, js in pos.items():
            for a in js[1:]:
                d = xs[js[0]].numerator - xs[a].numerator
                assert d != 0 and d % (2*3**ell) == 0; pairs += 1
print("inequality (6) on %d factor ensembles from noncoprime cycles (rank zero raised in %d cycles): largest entropy/bound %.3f; at most 3(l+1) phase cells; %d repeated-factor pairs all differ by a multiple of 2*3^l"
      % (tests, raised0, tight, pairs))
