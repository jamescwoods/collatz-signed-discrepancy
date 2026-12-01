# Independent check of the intermediate bridge: m < 2^14, 558 slopes on [2^14, 2^20), 102 CF bands, linear form below 2^262144.
import sys, csv
from fractions import Fraction as Fr
from math import gcd, log2
# --- my own rational enclosure of ln2, ln3, theta = log2(3) -------------------
def atanh_bounds(x, terms=120):
    # atanh(x) = sum x^(2k+1)/(2k+1); remainder <= x^(2K+1)/((2K+1)(1-x^2))
    s = Fr(0); p = x
    for k in range(terms):
        s += p/(2*k+1); p *= x*x
    return s, s + p/((2*terms+1)*(1-x*x))
a3 = atanh_bounds(Fr(1, 3)); a5 = atanh_bounds(Fr(1, 5))
ln2 = (2*a3[0], 2*a3[1])                    # ln 2 = 2 atanh(1/3)
ln32 = (2*a5[0], 2*a5[1])                   # ln(3/2) = 2 atanh(1/5)
th_lo = 1 + ln32[0]/ln2[1]; th_hi = 1 + ln32[1]/ln2[0]
SC = 1 << 100
TL = (th_lo.numerator*SC)//th_lo.denominator        # floor
TH = -((-th_hi.numerator*SC)//th_hi.denominator)    # ceil
assert TH - TL <= 2
print("theta in [%d, %d]/2^100 ; width of rational enclosure 2^%.1f" % (TL, TH, log2(float(th_hi-th_lo))))
assert ln2[0] > Fr(69, 100) and 3*ln2[0] > Fr(207, 100) and 2**143 < 3**100
CUT = 285820186
# --- m < 2^14 : every admissible (m,k) has x_min <= cutoff ? -------------------
worst = 0
for m in range(1, 1 << 14):
    k = (m*TL)//SC + 1                        # smallest k with k - m*theta > 0
    assert (k-1)*SC <= m*TL and m*TH < k*SC   # k = floor(m theta)+1 certified
    gap = Fr(k*SC - m*TH, SC)                 # <= k - m*theta
    xmin = Fr(m)/(3*ln2[0]*gap)
    worst = max(worst, xmin)
print("m < 2^14: sup of m/(3 ln2 (k-m theta)) = %.1f  (cutoff %d)" % (float(worst), CUT))
# their cutoff comes from the slightly different exact form M 2^K/(3(2^K-3^M)); recompute that too
best = 0
for M in range(1, 1 << 14):
    t = 3**M; K = t.bit_length(); d = (1 << K) - t
    v = (M << K)//(3*d)
    if v > best: best, arg = v, (M, K)
print("max floor(M 2^K/(3(2^K-3^M))) for M < 2^14 =", best, "at", arg)
# --- 2^14 <= m < 2^20 ----------------------------------------------------------
rows = []
for m in range(1 << 14, 1 << 20):
    k = (m*TL)//SC + 1
    assert (k-1)*SC <= m*TL and m*TH < k*SC
    if gcd(k, m) != 1: continue
    gapn = k*SC - m*TH                         # gap*SC, lower bound of k - m theta
    # x_min <= m/(3 ln2 gap) <= 100 m /(207 gap)
    if 100*m*SC <= CUT*207*gapn: continue
    # x_max < 100 m/(69 gap); least ell with 2*3^ell > that
    ell = 0
    while 2*3**ell*69*gapn <= 100*m*SC: ell += 1
    cells = 2*(ell+1)
    assert 16*(ell+1) < m
    lhs = cells**400 << (172*(ell+1)+25)
    assert lhs < m**400
    margin = log2(m) - log2(cells) - 0.43*(ell+1) - 1/16
    rows.append((margin, m, k, ell))
rows.sort()
print("[2^14,2^20): surviving slopes:", len(rows), "| largest window:", max(r[3] for r in rows),
      "at", [(r[1], r[2]) for r in rows if r[3] == max(x[3] for x in rows)], "| three smallest margins (bits):",
      [(round(r[0], 3), r[1], r[2], r[3]) for r in rows[:3]])
# sensitivity: largest beta each of these rows would carry
def maxbeta(m, ell): return (log2(m) - log2(2*(ell+1)) - 1/16)/(ell+1)
mb = min((maxbeta(r[1], r[3]), r[1]) for r in rows)
print("largest beta the 558 rows carry: %.5f (at m = %d)" % mb)
# those with k >= floor(m theta)+2: x_min < m/(3 ln2) < m < cutoff
assert (1 << 20) < CUT
# --- CF bands and linear form for m < 2^262144 --------------------------------
body = [r for r in csv.reader(open(sys.argv[1])) if r and r[0][:1].isdigit()]
slabs = [(int(r[0]), int(r[1]), int(r[2]), int(r[3])) for r in body]
assert len(slabs) == 108 and slabs[0][0] == 14 and slabs[-1][1] == 262144
assert all(slabs[i][1] == slabs[i+1][0] for i in range(107))
sl = min(73 + 4*j - qb - 2 for j, u, qb, ell in slabs)
print("linear form rows: min of 73+4j-(qbits+2) =", sl, "; with the true exponent 4.1313*j the min of 73+4.1313j-qbits-2 = %.1f" % min(73 + 4.1313*j - qb - 2 for j, u, qb, ell in slabs))
# 50508/31867 for 1 <= m < 2^14
p, q = 50508, 31867
errn_hi = max(abs(q*TL - p*SC), abs(q*TH - p*SC))           # |q theta - p| * SC upper bound
assert gcd(p, q) == 1 and q > (1 << 14) and 2*(1 << 14)*errn_hi < SC and q.bit_length()+2 < 73
print("50508/31867: |q theta - p| <= %.3e, m|q theta - p| < %.3f for m < 2^14" % (errn_hi/SC, (1 << 14)*errn_hi/SC))
bands = [s for s in slabs if s[0] >= 20]
assert len(bands) == 102 and bands[0][0] == 20
out = []
for j, u, qb, ell in bands:
    a, b = (43, 100) if j < 36 else (7, 16)
    cells = 2*(ell+1)
    assert 16*(ell+1) < (1 << j)
    assert (cells**(16*b) << (16*a*(ell+1)+b)) < (1 << (16*b*j))
    # ell from cf7 satisfies 3^ell > 2^(u+2) q, hence 2*3^ell > x_max: x_max < 100 m 2q/69 < 2^(u+2) q
    out.append((j - log2(cells) - a/b*(ell+1) - 1/16, j, u, ell, "%d/%d" % (a, b)))
out.sort()
print("102 bands: smallest margins (bits):", [(round(o[0], 3),) + o[1:] for o in out[:3]])
# what beta would the bands carry at 43/100 everywhere?
print("largest beta the bands carry: %.5f" % min((j - log2(2*(ell+1)) - 1/16)/(ell+1) for j, u, qb, ell in bands))
