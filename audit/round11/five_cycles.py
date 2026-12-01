# Independent finite certificate for 5x+1 cycles of span <= 2 with 2 <= m < 2^128 (my own code; nothing imported
# from the archive).  Method: single-factor count -> small-gap slopes by a determinant sweep (cross-checked by brute
# force for m < 2^22 and by Legendre's criterion above 2^60) -> cell-capacity test -> rank-zero residues -> replay.
from fractions import Fraction as Fr
from math import gcd
import mpmath as mp, sys, time
mp.mp.prec = 700
th = mp.log(5, 2)
SC = 1 << 400
LTH = int(mp.floor(th*SC)) - 1; UTH = LTH + 3            # LTH/SC < theta < UTH/SC
assert mp.mpf(LTH)/SC < th < mp.mpf(UTH)/SC
def cdiv(a, b): return -(-a//b)
def len5(z):
    l = 0; p = 1
    while p <= z: p *= 5; l += 1
    return l                                               # least l with 5^l > z
def capof(m, k):
    gap = k*SC - m*UTH                                     # scaled lower bound for k - m*theta
    if gap <= 0: return None
    return cdiv(400*m*SC, 345*gap)                         # >= 4m/(5 ln2 (k - m theta)) >= max z   (ln 2 > .69)
def survivor(m, k):
    c = capof(m, k)
    if c is None or gcd(m, k) != 1 or not (2*m < k < 3*m) or c < m: return None
    l = len5(c)
    return c if (l + 1)*(1 << l) >= m else None
# convergents of theta
a_, b_ = LTH, SC; p0, q0, p1, q1 = 0, 1, 1, 0; conv = []
while q1.bit_length() <= 140:
    t, r = divmod(a_, b_); a_, b_ = b_, r
    p0, q0, p1, q1 = p1, q1, t*p1 + p0, t*q1 + q0; conv.append((p1, q1))
def band_candidates(j):
    base = 1 << j; hi = 2*base
    p, q = max(((p, q) for p, q in conv if q <= hi), key=lambda z: z[1])
    ell = 0
    while (ell + 2)*(1 << (ell + 1)) < base: ell += 1        # largest ell with (ell+1) 2^ell < 2^j
    gapup = cdiv(2*hi*SC, 5**ell)                            # any survivor has  k - m theta < 2*hi/5^ell
    res = max(abs(q*LTH - p*SC), abs(q*UTH - p*SC))
    tmin = -(hi*res//SC + 1); tmax = (q*gapup + hi*res)//SC + 1
    out = []
    inv = pow(p, -1, q) if q > 1 else 0
    for t in range(tmin, tmax + 1):
        m = base + ((-t*inv - base) % q if q > 1 else 0)
        while m < hi:
            k, rem = divmod(t + p*m, q); assert rem == 0
            c = survivor(m, k)
            if c is not None: out.append((m, k, c))
            m += q
    return out
def cell_reject(m, k, cap):
    for ell in range(1, len5(cap) + 1):
        cuts = sorted({0, m} | {(-t*k) % m for t in range(ell + 1)}); Rm = 5**ell
        for a, z in zip(cuts, cuts[1:]):
            n = z - a
            if n > (1 << ell)*(1 + ((3*m*m + 7*cap*(n - 1))//(10*m))//Rm): return True
    return False
def zero_starts(m, k, cap):
    ell = len5(cap); mod = 5**ell
    res = {0}; shift = 1
    for s in range(ell, 0, -1):                              # position -s has rank s*k mod m
        rank = (s*k) % m; nxt = (rank - k) % m; d = (k + nxt - rank)//m
        adds = (1,) if rank == 0 else (1, 2)
        res = {(5*x + c*shift) % mod for x in res for c in adds}
        shift = (shift << d) % mod
    inv = pow(shift, -1, mod)
    return sorted(n for n in ((u*inv) % mod for u in res) if n and n <= cap and n & 1)
def replay(m, k, n):
    x = n; H = 0; mn = x
    for i in range(1, m + 1):
        v = 5*x + 1; d = (v & -v).bit_length() - 1; x = v >> d; H += m*d - k
        if H < 0 or H > 2*m: return None
        if x == n and i < m: return None
        mn = min(mn, x)
    return mn if (x == n and H == 0) else None
if __name__ == '__main__':
    t0 = time.time(); cands = []; hard = []; starts = 0; sols = set()
    for j in range(1, 128):
        cands += band_candidates(j)
    cands = sorted(set(cands))
    for m, k, c in cands:
        if cell_reject(m, k, c): continue
        hard.append((m, k, c))
        for x in zero_starts(m, k, c):
            starts += 1
            y = replay(m, k, x)
            if y is not None: sols.add((m, k, y))
    print('determinant candidates %d (claimed 307); cell survivors %d (claimed 14); rank-zero starts %d (claimed 22235); largest surviving m %d (claimed 97879)' % (len(cands), len(hard), starts, max(m for m, k, c in hard)))
    print('cycles (m, k, odd minimum):', sorted(sols))
    print('hard rows (m, k, log2 cap):', [(m, k, c.bit_length()) for m, k, c in hard])
    print('%.0f s' % (time.time() - t0))
    # ---- cross-check 1: brute force over every m < 2^22 (k = ceil(m theta) and the next k)
    import pickle
    brute = set()
    for m in range(2, 1 << 22):
        k = m*LTH//SC + 1
        for kk in (k, k + 1):
            if survivor(m, kk) is not None: brute.add((m, kk))
    det = {(m, k) for m, k, c in cands if m < (1 << 22)}
    print('brute force over all m < 2^22: %d survivors; determinant sweep there: %d; identical: %s' % (len(brute), len(det), brute == det))
    # ---- cross-check 2: above 2^60 every survivor has k - m theta < 1/(2m), hence is an upper convergent (Legendre)
    big = [(m, k, c) for m, k, c in cands if m >= (1 << 60)]
    cs = set(conv)
    print('candidates with m >= 2^60: %d ; all are convergents of theta: %s' % (len(big), all((k, m) in cs for m, k, c in big)))
    for j in range(60, 128):
        ell = 0
        while (ell + 2)*(1 << (ell + 1)) < (1 << j): ell += 1
        assert Fr(4*2**(j + 1), 5**ell) < Fr(1, 2**(j + 2)), j                # 2*hi/5^ell < 1/(2*hi) : Legendre applies on the band
    upp = [(p, q) for p, q in conv if (1 << 60) <= q < (1 << 128) and p*SC > q*UTH and survivor(q, p) is not None]
    print('   upper convergents in [2^60, 2^128) that survive the single-factor test: %d ; same set as the sweep: %s' % (len(upp), {(q, p) for p, q in upp} == {(m, k) for m, k, c in big}))
    pickle.dump((cands, hard), open('five_cands.pkl', 'wb'))
