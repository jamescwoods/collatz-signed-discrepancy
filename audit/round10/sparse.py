# Independent checks of the sparse-defect partition functions (my own code; nothing imported from the archive).
from fractions import Fraction as Fr
from itertools import product
from math import gcd
import mpmath as mp, random
mp.mp.dps = 40
th = mp.log(3, 2); c = 2 - th
RATE = mp.mpf('0.3086'); GRID = mp.mpf(2)/16384 + mp.mpf(2)/10**9
def L2(x): return mp.log(x, 2)
# ---------- generic transfer DP: caps[j] = largest allowed mark at position j, d[j] = base clock from j to j+1 ----------
def Z_dp(caps, d, t):
    z = [1 if e == 0 else (t if e <= caps[0] else 0) for e in range(3)]
    for j in range(1, len(caps)):
        dj = d[j-1]; nz = []
        for e2 in range(3):
            if e2 > caps[j]: nz.append(0); continue
            s = sum(z[e1] for e1 in range(3) if dj + e2 - e1 >= 1)
            nz.append(s*(t if e2 else 1))
        z = nz
    return sum(z)
def Z_brute(caps, d, t):
    tot = 0
    for w in product(*(range(cp+1) for cp in caps)):
        if all(dd + y - x >= 1 for dd, x, y in zip(d, w, w[1:])): tot += t**sum(1 for x in w if x)
    return tot
rng = random.Random(3); n = 0
for _ in range(4000):
    L = rng.randint(1, 7); caps = [rng.randint(0, 2) for _ in range(L)]; d = [rng.randint(1, 2) for _ in range(L-1)]; t = Fr(rng.randint(1, 9), 20)
    assert Z_dp(caps, d, t) == Z_brute(caps, d, t); n += 1
    if L >= 2:                      # repair inequality at every cut, z = number of positive colours actually available (<= 2)
        whole = Z_brute(caps, d, t)
        for cut in range(1, L):
            left = Z_brute(caps[:cut], d[:cut-1], t); right = Z_brute(caps[cut:], d[cut:], t)
            if 2*t < 1: assert (1-2*t)*left*right <= whole <= left*right
print("transfer recursion = brute force on %d random environments; (1-2t) Z_U Z_V <= Z_UV <= Z_U Z_V at every cut" % n)
# single-site environment change costs at most -log2(1-2t)
worst = 0
for _ in range(3000):
    L = rng.randint(2, 7); caps = [rng.randint(0, 2) for _ in range(L)]; d = [rng.randint(1, 2) for _ in range(L-1)]; t = Fr(1, 10)
    s = rng.randrange(L); caps2 = caps[:]; caps2[s] = rng.randint(0, 2); d2 = d[:]
    if s < L-1: d2[s] = rng.randint(1, 2)
    r = Z_brute(caps, d, t)/Z_brute(caps2, d2, t)
    worst = max(worst, float(max(r, 1/r)))
print("single-site change: max ratio of partition sums %.5f <= 1/(1-2t) = %.5f" % (worst, 1/0.8))
assert worst <= 1.25 + 1e-12

# ---------- binary pairs, 1.43 <= S <= 2 ----------
def binary_brute_check():
    tests = 0; t = Fr(1, 3)
    for m in range(5, 24):
        for k in range(3*m//2 + 1, 2*m):
            if gcd(k, m) != 1 or not (2*(2*m-k) < m): continue           # need c_m < 1/2
            cm = 2*m - k
            for bnd in sorted({m-1, (7*m)//10, (6*m)//10, cm}):
                if bnd < cm: continue                                    # need c_m < B
                ranks = [(-j*k) % m for j in range(m)]
                elig = [i <= bnd for i in ranks]
                wrap = [i + cm >= m for i in ranks]                      # base clock 1 on these edges
                for start in range(m):
                    for N in (1, 2, 5, 8):
                        caps = [1 if elig[(start+j) % m] else 0 for j in range(N)]
                        d = [1 if wrap[(start+j) % m] else 2 for j in range(N-1)]
                        Zb = Z_brute(caps, d, t)
                        npairs = sum(1 for j in range(N-1) if wrap[(start+j) % m] and elig[(start+j) % m])
                        # every such source has an eligible target, and pairs are disjoint
                        for j in range(N-1):
                            if wrap[(start+j) % m] and elig[(start+j) % m]:
                                assert elig[(start+j+1) % m] and not wrap[(start+j+1) % m]
                        assert Zb == (1+t)**(sum(caps) - 2*npairs)*(1+t+t*t)**npairs
                        # holes weighting gives the same polynomial
                        Zh = sum(t**(sum(caps) - sum(w)) for w in product(*(range(cp+1) for cp in caps)) if all(dd + y - x >= 1 for dd, x, y in zip(d, w, w[1:])))
                        assert Zh == Zb
                        tests += 1
    return tests
print("binary product formula (1+t)^free (1+t+t^2)^pairs verified by enumeration on %d windows, marks and holes" % binary_brute_check())
def PB(B, t):
    u = max(mp.mpf(0), B - 1 + c)
    return B*L2(1+t) - u*L2((1+t)**2/(1+t+t*t))
def alpha_bound(S, t): return (RATE - PB(mp.mpf(S)-1, t) - GRID)/L2(1/t)
rows = [('1.43', '.2466', '.0848'), ('1.45', '.2233', '.0819'), ('1.48', '.1956', '.0783'), ('1.50', '.1805', '.0762'), ('1.53', '.1617', '.0735'),
        ('1.55', '.1511', '.0720'), ('1.58', '.1375', '.0699'), ('1.60', '.1343', '.0694'), ('1.65', '.1304', '.0691'), ('1.70', '.1270', '.0687'),
        ('1.75', '.1238', '.0684'), ('1.80', '.1209', '.0681'), ('1.85', '.1182', '.0678'), ('1.90', '.1157', '.0675'), ('1.95', '.1133', '.0672'), ('2', '.1112', '.0670')]
print("binary pair pressure: S, their t, their alpha, my bound at their t, my best bound over t (at t*)")
for S_, t_, A_ in rows:
    mine = alpha_bound(S_, mp.mpf(t_))
    assert mine > mp.mpf(A_), (S_, mine)
    f = lambda tt: -alpha_bound(S_, tt)
    best = max((alpha_bound(S_, mp.mpf(i)/2000), mp.mpf(i)/2000) for i in range(40, 1200))
    print("   %-5s %-6s %-6s %.5f   %.5f (t = %.4f)" % (S_, t_, A_, float(mine), float(best[0]), float(best[1])))
print("S = 2: holes bound gives alpha < 1 - %.4f = %.4f" % (float(alpha_bound('2', mp.mpf('.1112'))), 1 - float(alpha_bound('2', mp.mpf('.1112')))))

# ---------- ternary, 2 < S < 3: F(128)/128 on the continuous circle ----------
def F_cont(S, t, L, cc):
    S = mp.mpf(S); fr = S - mp.floor(S)
    cuts = {mp.mpf(0), mp.mpf(1)}
    for j in range(L):
        cuts.add((-j*cc) % 1); cuts.add((fr - j*cc) % 1)
    cuts = sorted(cuts); acc = mp.mpf(0)
    for x, y in zip(cuts, cuts[1:]):
        if y - x < mp.mpf(10)**-30: continue
        v = (x+y)/2; caps = []; d = []
        for j in range(L):
            caps.append(min(2, int(mp.floor(S - v))) if S < 3 else 2)
            if j < L-1: d.append(1 if v + cc >= 1 else 2)
            v = (v + cc) % 1
        acc += (y-x)*L2(Z_dp(caps, d, t))
    return acc/L
t10 = mp.mpf(1)/10; cb = -L2(1 - 2*t10); eps = 6*(mp.mpf(2)**-14 + 128*mp.mpf(2)/10**9) + mp.mpf(8)/10**9
print("ternary: c_b = %.6f, per-letter coupling charge c_b*eps = %.6f" % (float(cb), float(cb*eps)))
claimed = {'2.05': ('.0664', 307654), '2.1': ('.0662', 307684), '2.25': ('.0659', 307863), '2.5': ('.0657', 307819), '2.75': ('.0655', 307768), '3': ('.0654', 307773)}
for S_, (A_, cost_) in claimed.items():
    Sv = mp.mpf('2.9999999999') if S_ == '3' else mp.mpf(S_)
    f128 = F_cont(Sv, t10, 128, c)
    cost = f128 + cb*eps + mp.mpf(A_)*L2(10)
    # largest alpha this row could support
    amax = (RATE - f128 - cb*eps)/L2(10)
    print("   S = %-5s F(128)/128 = %.6f  cost at alpha = %s: %.6f (archive ceiling %.6f)  < .3086: %s ; alpha could be %.5f" % (S_, float(f128), A_, float(cost), cost_/1e6, cost < RATE, float(amax)))
    assert cost < RATE
# sub/super-additivity sanity on the continuous model and convergence in L
for S_ in ('2.25', '2.9999999999'):
    vals = {L: F_cont(mp.mpf(S_), t10, L, c)*L for L in (16, 32, 64, 128)}
    for L in (16, 32, 64):
        assert vals[2*L] <= 2*vals[L] + mp.mpf(10)**-20 and vals[2*L] >= 2*vals[L] - cb - mp.mpf(10)**-20
    print("   S = %s: F(L)/L for L = 16, 32, 64, 128: %s" % (S_[:4], ", ".join("%.6f" % float(vals[L]/L) for L in (16, 32, 64, 128))))
# binary sub-ensemble at S = 2 computed by the same code must agree with the closed form
f2 = F_cont(mp.mpf(2), t10, 128, c)
closed = (128*L2(1+t10) - 127*c*L2((1+t10)**2/(1+t10+t10*t10)))/128
print("   check S = 2, t = 1/10: transfer %.8f vs closed pair formula %.8f" % (float(f2), float(closed)))
