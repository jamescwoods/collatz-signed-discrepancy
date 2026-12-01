# Entropy ceilings, the 001011 mask, asymptotic thresholds, and the term-count barrier (my own code).
import itertools, math
from fractions import Fraction as Fr
from collections import Counter
import mpmath as mp
mp.mp.dps = 40
theta = mp.log(3, 2)
H = lambda probs: -sum(p*mp.log(p, 2) for p in probs if p > 0)
# ---- (a) ceilings: min over t of log2( 2 sum_{a odd <= n} t^(a^2) / t^n )
def cap(n):
    f = lambda t: mp.log(2*sum(t**(a*a) for a in range(1, n + 1, 2))/t**n, 2)
    t = mp.findroot(mp.diff(f, mp.mpf('0.9')) and (lambda u: mp.diff(f, u)), mp.mpf('0.9') if n < 8 else mp.mpf('0.96'))
    return t, f(t)
claimed = {3: '1.811278126', 7: '2.447753933', 13: '2.897193197', 25: '3.369023444'}
caps = {1: mp.mpf(1)}
print("(a) finite-support ceilings (true minimum over t, and the paper's rounded-up value)")
for n in (3, 7, 13, 25):
    t, v = cap(n); caps[n] = v
    print("    n=%2d  minimizing t=%s  minimum=%s  paper %s  %s" % (n, mp.nstr(t, 8), mp.nstr(v, 12), claimed[n], "ok" if v < mp.mpf(claimed[n]) and mp.mpf(claimed[n]) - v < mp.mpf('1e-8') else "CHECK"))
print("    n=3 minimum equals 1 + H2(1/4) = %s (last round's constant)" % mp.nstr(1 + H([mp.mpf(1)/4, mp.mpf(3)/4]), 12))
# Gaussian-with-jitter value at the same second moment, for comparison
for n in (3, 7, 13):
    print("    Gaussian jitter bound at total cost %d: %s" % (n, mp.nstr(mp.log(2*mp.pi*mp.e*(mp.mpf(n)/4 + mp.mpf(1)/12), 2)/2, 10)))
# ---- (b) the mask 001011 with independent pairs, three levels, lags uniform mod 6
mask = [0, 0, 1, 0, 1, 1]; at = lambda x: mask[x % 6]
v0 = Counter(mask); v1 = Counter(); v2 = Counter()
for j, a in itertools.product(range(6), repeat=2):
    v1[at(j + a) - at(j)] += 1
    for b in range(6): v2[at(j + a + b) - at(j + a) - at(j + b) + at(j)] += 1
law = Counter()
for (x, n0), (y, n1), (z, n2) in itertools.product(v0.items(), v1.items(), v2.items()): law[x + y + z] += n0*n1*n2
tot = sum(law.values()); g = math.gcd(*law.values())
vec = [law[k]//g for k in range(-3, 5)]
second = Fr(sum(law[k]*(2*k - 1)**2 for k in law), tot)
h_mask = H([mp.mpf(law[k])/tot for k in law]); h_bin = H([mp.mpf(math.comb(7, k))/128 for k in range(8)])
print("(b) mask 001011: law on -3..4 proportional to %s (total %d); E(2W-1)^2 = %s; entropy %s; Bin(7,1/2) entropy %s; ceiling %s; gap to ceiling %s"
      % (vec, sum(vec), second, mp.nstr(h_mask, 12), mp.nstr(h_bin, 12), claimed[7], mp.nstr(mp.mpf(claimed[7]) - h_mask, 4)))
# is any length-6 or length-8 periodic mask worse (uniform lags)?
def mask_entropy(m):
    L = len(m); f = lambda x: m[x % L]
    a0 = Counter(m); a1 = Counter(); a2 = Counter()
    for j, a in itertools.product(range(L), repeat=2):
        a1[f(j + a) - f(j)] += 1
        for b in range(L): a2[f(j + a + b) - f(j + a) - f(j + b) + f(j)] += 1
    lw = Counter()
    for (x, n0), (y, n1), (z, n2) in itertools.product(a0.items(), a1.items(), a2.items()): lw[x + y + z] += n0*n1*n2
    T = sum(lw.values()); return H([mp.mpf(v)/T for v in lw.values()])
best = max(((mask_entropy(m), m) for L in (2, 3, 4, 5, 6, 7, 8) for m in itertools.product((0, 1), repeat=L)), key=lambda z: z[0])
print("    largest three-level entropy over all periodic masks of period <= 8 (uniform lags): %s at %s" % (mp.nstr(best[0], 12), "".join(map(str, best[1]))))
# ---- (c) asymptotic thresholds
h = {1: mp.mpf(1), 2: mp.mpf(claimed[3]), 3: mp.mpf(claimed[7]), 4: mp.mpf(claimed[13])}
P = mp.mpf('5.116201')
print("(c) asymptotic thresholds from the ceilings")
bmin = None; gmin = None
for r in (1, 2, 3):
    ps = 1 + r*h[r+1]/h[r]; b = r*theta/(h[r]*ps); gm = 3*r*theta/h[r] - ps
    print("    levels %d,%d: crossover p=%s  beta=%s  gamma=%s" % (r, r + 1, mp.nstr(ps, 8), mp.nstr(b, 8), mp.nstr(gm, 8)))
    bmin = b if bmin is None else min(bmin, b); gmin = gm if gmin is None else min(gmin, gm)
bt = 4*theta/(h[4]*P); gt = 12*theta/h[4] - P
print("    top p=%s: beta=%s gamma=%s  | minima: beta %s (claimed 0.42685), gamma %s (claimed 798/625 = %s)" % (mp.nstr(P, 7), mp.nstr(bt, 8), mp.nstr(gt, 8), mp.nstr(min(bmin, bt), 9), mp.nstr(min(gmin, gt), 9), mp.nstr(mp.mpf(798)/625, 6)))
# brute force over the whole height range, as a check that no height in [1, P] does better for the adversary
def need(p, g, beta_mode):
    best = mp.mpf(1)                                    # single factor
    for r in (2, 3, 4):
        d = r - sum(max(mp.mpf(0), m + 2 - p) for m in range(r))
        best = max(best, d/h[r]) if d > 0 else best
    return best
worst_b = min(theta*need(p, 0, True)/p for p in [1 + mp.mpf(k)/20000*(P - 1) for k in range(20001)])
worst_g = min(3*theta*need(p, 0, False) - p for p in [1 + mp.mpf(k)/20000*(P - 1) for k in range(20001)])
print("    scan of 20001 heights in [1, 5.116201]: least required beta %s, least required gamma at 4/3 %s" % (mp.nstr(worst_b, 8), mp.nstr(worst_g, 8)))
# ---- (d) Newton / Prouhet-Tarry-Escott floor: no stencil of order m with fewer than 2m unit terms
def has_small_stencil(m, span):
    # search multisets P, N of equal size s <= m-1 on {0..span}, disjoint, with equal power sums through m-1
    for s in range(1, m):
        seen = {}
        for ms in itertools.combinations_with_replacement(range(span + 1), s):
            key = tuple(sum(x**k for x in ms) for k in range(1, m))
            seen.setdefault(key, []).append(ms)
        for key, lst in seen.items():
            for a, b in itertools.combinations(lst, 2):
                if not set(a) & set(b): return True
    return False
print("(d) stencils divisible by (z-1)^m with fewer than 2m unit terms, support in [0,14]:", {m: has_small_stencil(m, 14) for m in (2, 3, 4, 5)})
# the method's own floor at height 207/20 and width 1/3, and at height 4 and width 1/2
def floor_h(r):
    if r == 1: return mp.mpf(1)
    if r == 2: return mp.mpf(1)                        # the paper allows even 1 here
    return mp.log(2*mp.pi*mp.e*((1 + r*(r - 1))/mp.mpf(4) + mp.mpf(1)/12), 2)/2
p = mp.mpf(207)/20
vals = [(r, min(r, p - 1)*theta/(p*floor_h(r))) for r in range(1, 40)]
print("    best width the uniform-cost-plus-Gaussian certificate could reach at height 207/20: %s at r=%d (needs to exceed 1/3 to prove 4/3)" % (mp.nstr(max(v for _, v in vals), 6), max(vals, key=lambda z: z[1])[0]))
p = mp.mpf(4)
vals = [(r, min(r, p - 1)*theta/(p*(floor_h(r) if r != 2 else mp.mpf('1.6')))) for r in range(1, 40)]
print("    same at height 4: %s at r=%d (needs to exceed 1/2 to prove 3/2)" % (mp.nstr(max(v for _, v in vals), 6), max(vals, key=lambda z: z[1])[0]))
