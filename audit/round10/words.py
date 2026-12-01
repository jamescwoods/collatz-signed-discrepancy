# Second, structurally different completeness check: enumerate every valuation word of span <= 4/3 for small odd periods
# (no bound on the size of the cycle elements), and keep the rational cycles whose reduced denominator divides one of the six d.
import sys, math
from fractions import Fraction as Fr
from math import gcd
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 16
targets = (5, 7, 11, 13, 295, 1201)
bs = sorted({b for d in targets for b in range(1, d+1) if d % b == 0})
found = {}; nwords = 0
def cyc(w):
    M = len(w); K = sum(w); D = 2**K - 3**M; C = 0; Kj = 0
    for d in w: C = 3*C + (1 << Kj); Kj += d
    return Fr(C, D)
for M in range(1, MMAX+1):
    kmin = (3**M).bit_length()                  # 2^K > 3^M
    kmax = int(M*math.log2(3 + 1201)) + 1       # x_min >= 1/b forces 2^(K/M) <= 3 + b
    for K in range(kmin, kmax+1):
        lim = 4*M                                # range of heights h_j = M K_j - j K must be <= 4M/3, i.e. 3*range <= 4M
        words = []
        def dfs(j, h, lo, hi, w):
            if j == M:
                if h == 0: words.append(tuple(w))
                return
            # remaining steps must bring h back to 0: h + sum_{rest}(M*delta - K) = 0, each delta >= 1
            dmax = (K - sum(w)) - (M - j - 1)
            for delta in range(1, dmax+1):
                h2 = h + M*delta - K
                if j == M-1 and h2 != 0: continue
                lo2, hi2 = min(lo, h2), max(hi, h2)
                if 3*(hi2 - lo2) > lim: 
                    if h2 > h and M*delta - K > 0 and 3*(hi2 - lo2) > lim: break     # larger delta only increases hi
                    continue
                w.append(delta); dfs(j+1, h2, lo2, hi2, w); w.pop()
        dfs(0, 0, 0, 0, [])
        for w in words:
            nwords += 1
            if any(M % t == 0 and w == w[:t]*(M//t) for t in range(1, M)): continue     # not least period
            x = cyc(w)
            if x <= 0: continue
            b = x.denominator
            if b not in bs: continue
            # all elements of the cycle
            xs = [x]
            for d_ in w[:-1]: xs.append((3*xs[-1] + 1)/2**d_)
            mn = min(xs)
            found.setdefault(b, set()).add((mn.numerator, M))
print("words of span <= 4/3 enumerated for M <= %d: %d" % (MMAX, nwords))
for b in bs: print("   reduced b = %4d: (min numerator, M) = %s" % (b, sorted(found.get(b, []))))
table = {5: [(1, 1), (5, 1), (19, 3), (23, 3)], 7: [(5, 2), (7, 1)], 11: [(11, 1)], 13: [(1, 1), (13, 1), (283, 5), (319, 5)],
         295: [(59, 1), (295, 1), (977, 6), (1085, 6), (1105, 6), (1121, 3), (1213, 6), (1229, 6), (1357, 3)], 1201: [(1201, 1), (1339, 7)]}
for d in targets:
    mine = sorted((x*(d//b), M) for b in bs if d % b == 0 for (x, M) in found.get(b, []))
    print("d = %4d: %s  matches page 1: %s" % (d, mine, mine == table[d]))
