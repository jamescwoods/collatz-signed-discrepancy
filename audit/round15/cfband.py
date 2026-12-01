# Independent witnesses for long continued-fraction band tables (rows: j u bits(q) ell slack) of theta = log2(7).
# theta from Arb; reduced fractions from my own half-GCD; every row re-verified with exact integer tests.
import sys, time
from flint import arb, fmpz, ctx
from myhgcd import hgcd, step
t0 = time.time()
rows = []
for fn in sys.argv[1:]:
    for line in open(fn).read().splitlines()[1:]:
        f = line.split()
        if len(f) >= 4: rows.append(tuple(map(int, f[:5])))
TOP = max(r[1] for r in rows); B = 2*TOP + 1024
ctx.prec = B + 300
x = arb(7).log()/arb(2).log()
man, exp = x.mid().man_exp(); rman, rexp = x.rad().man_exp()
man = fmpz(man); exp = int(exp); rman = fmpz(rman); rexp = int(rexp)
E = max(-exp, -rexp); assert E > B
lo_n = (man << (E + exp)) - (rman << (E + rexp)); hi_n = (man << (E + exp)) + (rman << (E + rexp))
lower = lo_n >> (E - B); assert lower == hi_n >> (E - B)
del lo_n, hi_n, man, x
print('Arb log2(7) to %d bits, %.0f s' % (B, time.time() - t0), flush=True)
# 2^79 < 7^... : need a certified rational lower bound for log2 7 to test 7^ell > 16*2^u*Q without huge powers
# 7^5 = 16807 > 2^14 = 16384, so log2 7 > 14/5 = 2.8
assert 7**5 > 2**14
prev = None; ok = 0; minslack = None
for (j, u, qb, ell, slack) in rows:
    assert prev is None or j == prev, 'bands not contiguous'
    prev = u
    b = 2*u + 680; a = lower >> (B - b); d = fmpz(1) << b; t1 = time.time()
    M, det, tail, c, r = hgcd(a, d, b - u - 12)
    while True:
        p, q = M[0], M[2]
        lo = q*a - p*d; hi = lo + q
        if q > (fmpz(1) << u) and (abs(lo) << (u + 1)) < d and (abs(hi) << (u + 1)) < d: break
        M, det, tail, c, r = step(M, det, tail, c, r)
    pp, qq = M[1], M[3]
    assert abs(p*qq - pp*q) == 1 and q > (fmpz(1) << u)
    myb = q.bit_length()
    # 7^ell > 2^(14 ell / 5) >= 2^(u + myb + 4) > 16 * 2^u * Q
    cond1 = 14*ell >= 5*(u + myb + 4)
    cond2 = ((ell + 1) << ell) < (1 << j) if ell < 4000 else (ell + (ell + 1).bit_length() < j)
    s_ = j - ell - (ell + 1).bit_length()
    assert cond1 and cond2 and s_ == slack, (j, u, myb, qb, ell)
    ok += 1; minslack = s_ if minslack is None else min(minslack, s_)
    print('band 2^%d..2^%d: my witness has %d bits (table %d); 7^ell > 16*2^u*Q and (ell+1) 2^ell < 2^j hold with ell = %d; slack %d bits  [%.0f s]' % (j, u, myb, qb, ell, s_, time.time() - t1), flush=True)
print('rows verified with my own witnesses: %d of %d, contiguous from 2^%d to 2^%d, least slack %d bits, total %.0f s' % (ok, len(rows), rows[0][0], prev, minslack, time.time() - t0))
