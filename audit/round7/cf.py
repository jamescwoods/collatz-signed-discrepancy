# Independent reproduction of the 108 continued-fraction slabs (my own logarithm and Euclid loop).
import sys, time, csv
import mpmath as mp
t0 = time.time()
PREC = 526000
mp.mp.prec = PREC
th1 = mp.log(3)/mp.log(2)
mp.mp.prec = PREC + 4000
th2 = 1 + mp.log(mp.mpf(3)/2)/mp.log(2)          # different route, higher precision
diff = abs(th2 - th1)
agree_bits = -int(mp.floor(mp.log(diff, 2))) if diff != 0 else PREC
print("theta computed two ways agrees to 2^-%d (%.0f s)" % (agree_bits, time.time() - t0), flush=True)
assert agree_bits >= PREC - 40
EPSBITS = PREC - 200                              # |th - theta| < 2^-EPSBITS, generous
man, exp = int(th1.man), int(th1.exp)
assert exp < 0
n, d = man, 1 << (-exp)                            # th = n/d exactly
TH_N, TH_D = n, d
rows = list(csv.reader(open(sys.argv[1])))
hdr, body, tail = rows[0], rows[1:-1], rows[-1]
slabs = [(int(r[0]), int(r[1]), int(r[2]), int(r[3]), r[4]) for r in body]
assert len(slabs) == 108 and slabs[0][0] == 14 and slabs[-1][1] == 262144
assert all(slabs[i][1] == slabs[i+1][0] for i in range(107))            # contiguous tiling of [14, 262144)
assert all(s[4] == ('1/3' if s[0] < 36 else '1/2') for s in slabs)
assert sum(1 for s in slabs if s[0] < 36) == 22
# plain Euclid, convergents p/q of th
p0, p1, q0, q1 = 0, 1, 1, 0
steps = 0
def advance():
    global n, d, p0, p1, q0, q1, steps
    a, r = divmod(n, d)
    p0, p1 = p1, a*p1 + p0; q0, q1 = q1, a*q1 + q0
    n, d = d, r; steps += 1
def good(u):
    # rigorous: 2^(u+1) (|q th - p| + q 2^-EPSBITS) < 1
    if q1 <= (1 << u): return False
    num = abs(q1*TH_N - p1*TH_D)                   # |q th - p| * TH_D
    lhs = (num << (u + 1)) + ((q1*TH_D) >> (EPSBITS - u - 2)) + 1
    return lhs < TH_D
from math import gcd
bad = 0; maxside = 0.0; tight = None
for (j, u, qbits, ell, beta) in slabs:
    while not good(u): advance()
    assert gcd(p1, q1) == 1
    target = q1 << (u + 2)                         # need 3^ell > 2^(u+2) q
    e = int(target.bit_length()/1.5849625007211562)
    while 3**e > target: e -= 1
    while 3**e <= target: e += 1
    a_, b_ = (1, 3) if j < 36 else (1, 2)
    lhs_ok = ((3*(e + 1))**b_ << (a_*(e + 1))) < (1 << (b_*j))
    side = (mp.log(3*(e+1), 2) + mp.mpf(a_)/b_*(e+1))/j     # must be < 1
    if side > maxside: maxside = float(side); tight = (j, u, e)
    if not (q1.bit_length() == qbits and e == ell and lhs_ok):
        bad += 1; print("MISMATCH", j, u, q1.bit_length(), qbits, e, ell, lhs_ok, flush=True)
print("108 slabs: %d mismatches with the archive's (qbits, ell) or failed inequalities; Euclid steps %d; total %.0f s" % (bad, steps, time.time() - t0))
print("first slab", slabs[0][:4], "last slab", slabs[-1][:4], "| tightest slab: entropy side / j = %.4f at (j,u,ell) = %s" % (maxside, tight))
