# Independent exact count of E_m(m^-2) = #{(i,j,u,v): |f_i+f_j-f_u-f_v| <= m^-2}, f_i = 2^(-i/m)  (my own code).
import sys, time
import numpy as np
import mpmath as mp
mp.mp.dps = 90
BITS = 60; SC = 1 << BITS
def floors(m):
    out = np.empty(m, dtype=np.int64)
    two = mp.mpf(2)
    for i in range(m):
        v = two**(-mp.mpf(i)/m)*SC
        fl = mp.floor(v); fr = v - fl
        assert i == 0 or mp.mpf(10)**-40 < fr < 1 - mp.mpf(10)**-40      # the floor is certain
        out[i] = int(fl)
    return out
def count(F, g):
    """sum over ordered pairs of unordered index pairs P,P' (weights 1 on the diagonal i=j, 2 off it) with |s_P - s_P'| <= g"""
    m = len(F); N = m*(m+1)//2
    key = np.empty(N, dtype=np.int64); p = 0
    for i in range(m):
        seg = (F[i] + F[i:]) << 1          # 2*s
        seg[1:] |= 1                        # low bit marks off-diagonal (weight 2)
        key[p:p+m-i] = seg; p += m - i
    key.sort()
    s = key >> 1
    w = (1 + (key & 1)).astype(np.int64)
    del key
    cw = np.concatenate(([0], np.cumsum(w)))
    tot = 0; CH = 1 << 20
    for a in range(0, N, CH):
        sa = s[a:a+CH]
        lo = np.searchsorted(s, sa - g, 'left'); hi = np.searchsorted(s, sa + g, 'right')
        tot += int(np.sum(w[a:a+CH]*(cw[hi] - cw[lo]), dtype=np.int64))
    return tot
claimed = {1000: 4794620, 5000: 116402532, 6000: 168373852, 15601: 1148737565}
for m in [int(x) for x in sys.argv[1:]] or [20, 64, 1000]:
    t0 = time.time()
    F = floors(m); R = SC//(m*m)
    lower = count(F, R - 2); upper = count(F, R + 2)
    if m <= 24:
        from itertools import product
        Fl = [int(x) for x in F]
        ex = sum(1 for i, j, u, v in product(range(m), repeat=4) if abs(mp.mpf(2)**(-mp.mpf(i)/m) + mp.mpf(2)**(-mp.mpf(j)/m) - mp.mpf(2)**(-mp.mpf(u)/m) - mp.mpf(2)**(-mp.mpf(v)/m)) <= mp.mpf(1)/(m*m))
        assert ex == lower == upper, (ex, lower, upper)
    print("m = %5d: lower %d  upper %d  %s  non-permutation %d  E/m^2 = %.6f  claimed %s  [%.0f s]" % (
        m, lower, upper, "EXACT" if lower == upper else "BAND", lower - (2*m*m - m), lower/m**2, claimed.get(m, '-'), time.time() - t0), flush=True)
    if m in claimed: assert lower == upper == claimed[m]
