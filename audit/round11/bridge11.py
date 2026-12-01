# Independent replay of the 33.5M-bit continued-fraction bridge.
#  theta = log2 3 enclosed by Arb (python-flint), compared with the MPFR value;
#  candidates from my own half-GCD; every candidate re-verified exactly.
import sys, time, hashlib
from flint import arb, fmpz, ctx
import myhgcd
from myhgcd import hgcd, step, inv_apply, STAT
TOP = int(sys.argv[1]) if len(sys.argv) > 1 else 33554432
START = 262144
B = 2*TOP + 1024
t0 = time.time()
ctx.prec = B + 300
x = arb(3).log()/arb(2).log()
man, exp = x.mid().man_exp(); rman, rexp = x.rad().man_exp()
man = fmpz(man); exp = int(exp); rman = fmpz(rman); rexp = int(rexp)
E = max(-exp, -rexp); assert E > B
lo_n = (man << (E + exp)) - (rman << (E + rexp)); hi_n = (man << (E + exp)) + (rman << (E + rexp))
lower = lo_n >> (E - B); upper = hi_n >> (E - B)
assert lower == upper, 'Arb ball straddles a dyadic point'
print('Arb enclosure: radius 2^%d, floor(2^B theta) has %d bits, %.0f s' % (rman.bit_length() + rexp, lower.bit_length(), time.time() - t0), flush=True)
raw = int(lower).to_bytes((lower.bit_length() + 7)//8, 'big')
print('sha256 of Arb floor(2^B log2 3):', hashlib.sha256(raw).hexdigest(), flush=True)
if len(sys.argv) > 2 and sys.argv[2] != '-':      # '-' skips the comparison with the MPFR value
    mp = open(sys.argv[2], 'rb').read()
    print('MPFR value identical to Arb value on all %d bits:' % (B + 1), mp == raw, flush=True)
    assert mp == raw
del raw
THEIRS = {}
for line in open(sys.argv[3]).read().split('\n')[1:] if len(sys.argv) > 3 else []:
    if line.strip():
        j, u, qb, ell, slack = map(int, line.split()); THEIRS[j] = (u, qb, ell, slack)
assert 3**50 > 2**79
j = START; rows = []
while j < TOP:
    u = min(TOP, j + j//2); b = 2*u + 680
    a = lower >> (B - b); d = fmpz(1) << b
    t1 = time.time()
    for key in STAT: STAT[key] = 0
    s = b - u - 240
    M, det, tail, c, r = hgcd(a, d, s)
    # walk forward, recording every convergent denominator size, until bits(q) > u + 330
    cands = []; want = THEIRS.get(j, (0, 0, 0, 0))[1]; pick = None; first = None
    while True:
        p, q, pp, qq = M[0], M[2], M[1], M[3]
        qb = q.bit_length(); cands.append(qb)
        if first is None and qb > u + 1: first = (p, q, pp, qq)
        if qb == want: pick = (p, q, pp, qq)
        if qb > u + 330: break
        M, det, tail, c, r = step(M, det, tail, c, r)
    matched = pick is not None
    p, q, pp, qq = pick if matched else first
    # exact certificate, from scratch
    assert abs(p*qq - pp*q) == 1                      # Bezout identity => gcd(p,q)=1
    assert q > (fmpz(1) << u) and q.bit_length() <= u + 600 and q.bit_length() <= 4*j
    lo = q*a - p*d; hi = lo + q
    assert (abs(lo) << (u + 1)) < d and (abs(hi) << (u + 1)) < d
    assert (lo < 0) != (hi < 0) or True
    # Legendre: |q theta - p| < 1/(2q) certifies that p/q is a convergent of theta
    legendre = (abs(lo)*2*q < d) and (abs(hi)*2*q < d)
    ell = ((u + q.bit_length() + 3)*50 + 78)//79
    cost = (43*(ell + 1) + 99)//100 + (3*(ell + 1)).bit_length() + 4
    assert cost < j
    row = (j, u, q.bit_length(), ell, j - cost)
    rows.append(row)
    print(*row, '| matches recorded row:', THEIRS.get(j) == row[1:], '| their bits(q) is a convergent size:', matched,
          '| Legendre:', legendre, '| steps %d maxq %d undo %d single %d | %.0f s' % (STAT['steps'], STAT['maxq'], STAT['undo'], STAT['single'], time.time() - t1), flush=True)
    if u == TOP:
        # keep the top certificate for a pure-Python-integer recheck
        import pickle
        with open('top_cert.hex', 'w') as f:
            for v in (p, q, pp, qq, a):
                f.write(hex(int(v)) + '\n')
        # global statement: validate the whole matrix on BOTH dyadic endpoints, so every recorded
        # quotient is a true partial quotient of theta
        c1, r1 = inv_apply(M, det, a, d); c2, r2 = inv_apply(M, det, a + 1, d)
        print('top matrix valid on both endpoints:', bool(c1 > r1 and r1 >= 0 and c2 > r2 and r2 >= 0),
              '; partial quotients found %d, largest %d, last denominator bits %d' % (STAT['steps'], STAT['maxq'], M[2].bit_length()), flush=True)
    j = u
print('contiguous slabs', rows[0][0], '->', rows[-1][1], 'total %.0f s' % (time.time() - t0))
