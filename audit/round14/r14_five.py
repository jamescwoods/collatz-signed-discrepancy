# Round 14 cycles, multiplier five: my own block prices (C++ dynamic programme of mine) and exact height-slab cover.
from fractions import Fraction as Fr
from math import prod, ceil
import mpmath as mp, subprocess, sys, time, json
mp.mp.dps = 120
t0 = time.time()
TA = [(), (1,), (1,2), (1,2,3), (1,2,3,5), (1,2,3,5,7), (1,2,3,4,5,7), (1,2,3,4,5,7,11), (1,2,3,5,7,8,11,13), (1,2,3,4,5,7,9,11,13),
      (1,2,3,4,5,7,9,11,13,17), (1,2,3,5,7,8,9,11,13,17,19), (1,2,3,5,6,7,8,9,11,13,17,19), (1,2,3,4,5,7,9,11,13,16,17,19,23), (1,2,5,6,7,8,9,11,13,15,17,19,20,25)]
H = 55; D = 32768; G = 32768; eta = 1 - Fr(1, 2**20); GRID = 1024; J = 2**22; TH = Fr('2.32192'); assert 2**232192 < 5**100000
DEN = 10**18; C = 321928094887362347
assert mp.mpf(C)/DEN < mp.log(5, 2) - 2 < mp.mpf(C + 1)/DEN
def clog2_grid(x):
    v = 1024*mp.log(mp.mpf(x.numerator)/x.denominator, 2); k = int(mp.ceil(v)); assert k - v > mp.mpf(10)**-60
    return k
ws = [None]; widths = [1]
for a, T in enumerate(TA[1:], 1):
    q = [1]
    for d in T: q = [x - y for x, y in zip(q + [0]*d, [0]*d + q)]
    v = sum(c*c for c in q); b = [sum(q[i]*q[i + d] for i in range(len(q) - d)) for d in range(1, len(q))]
    s = sum(x for x in b if x > 0); t = -sum(x for x in b if x < 0); assert 2*(t - s) == v
    Z = Fr(t**(H + 1) - s**(H + 1), t - s)
    ws.append((v + 2*Fr(s**(H + 1))/Z)*Fr(D, D - 1)); widths.append(D*(len(q) - 1)**(H + 1))
hs = [Fr(1)]
for r in range(2, 16):
    var = (1 + (1 + Fr(1, G))*sum(ws[1:r]))/4
    hs.append(Fr((clog2_grid(Fr(1708, 100)*(var + Fr(1, 12))) + 1)//2, GRID))
assert (max(widths)*(G + 1)*128*J) << 20 < 1 << J
PR = {}
def prices(beta, L):
    if (beta, L) in PR: return PR[(beta, L)]
    b = beta*DEN; assert b.denominator == 1
    inp = ' '.join(map(str, [L, int(b)] + [int(h*GRID) for h in hs[1:]]))
    r = subprocess.run([sys.argv[1]], input=inp, text=True, capture_output=True, check=True)
    acc = list(map(int, r.stdout.split())); assert len(acc) == 14
    eps = Fr(12*L*(L + 1), DEN)
    cs = [beta/eta] + [(Fr(a, DEN*GRID*L) + eps*h)/eta for a, h in zip(acc, hs[1:])]
    PR[(beta, L)] = (cs, r.stderr.strip()); return PR[(beta, L)]
def certified(beta, L, cap, join=True):
    cs, info = prices(beta, L); cs = list(cs); joined = [False]*15
    if join:
        other = prices(beta, L - 1)[0]
        for r in range(2, 16):
            if (r*J)//3 >= L*(L - 1): cs[r - 1] = max(cs[r - 1], other[r - 1]); joined[r - 1] = True
    def cover(bit):
        ints = []
        for r in range(1, 16):
            W = max(widths[:r]); f = prod(1 + 2**(a + 6)*W**(a + 1) for a in range(r - 1))
            loss = r*(2 + (128*J - 1).bit_length()) + (f - 1).bit_length() + 8*r + 1000
            c = cs[r - 1]; h = hs[r - 1]; A = Fr(J + 1)/TH*c; B = (Fr(4*r + 10)/TH + 1)*c + loss + (0 if joined[r - 1] else L*h) + bit
            if r == 1:
                high = (J - B)/A
                if high >= 1: ints.append((Fr(0), high, 1))
                continue
            if A >= J: continue
            low = max(r + Fr(2*r + 4, J), (J + B)/(J - A)); high = (r*J - B)/A
            if low <= high: ints.append((low, high, r))
        until = Fr(0); last = None
        for low, high, r in sorted(ints):
            if low > until: return False, last
            if high > until: until = high; last = r
            if until >= cap: return True, r
        return until >= cap, last
    lo, hi = -J, J
    assert cover(lo)[0]
    while hi - lo > 1:
        mid = (lo + hi)//2
        if cover(mid)[0]: lo = mid
        else: hi = mid
    return lo, cs, joined, info
assert 1 + Fr('14.518735351') + Fr(3, J) < Fr('15.518737')
for beta, L, claim in (('.52865', 3072, 8825), ('.52885', 4096, 143)):
    for cap in ('15.518737', '15.65501'):
        bits, cs, joined, info = certified(Fr(beta), L, Fr(cap))
        print('beta %s, blocks %d/%d, cap %s: certified %d bits (claimed %d); joined levels %s; per-step prices x1e5 %s; %s  [%.0f s]'
              % (beta, L, L - 1, cap, bits, claim, [r + 1 for r in range(15) if joined[r]], [ceil(100000*x) for x in cs], info, time.time() - t0), flush=True)
# compare every price with the archive's stored exact vectors (data file only)
stored = json.load(open(sys.argv[2]))
for key, vec in stored.items():
    L, beta = key.split(':'); L = int(L)
    mine = prices(Fr(beta), L)[0]; theirs = [Fr(x) for x in vec]
    print('stored vector %s: %s' % (key, 'identical to mine in all 15 entries' if mine == theirs else 'DIFFERS: max (theirs - mine) = %.3e, min = %.3e' % (float(max(a - b for a, b in zip(theirs, mine))), float(min(a - b for a, b in zip(theirs, mine))))))
# where does it stop?
for beta in ('.5289', '.52895', '.529'):
    print('beta %s with blocks 4096/4095: %d bits' % (beta, certified(Fr(beta), 4096, Fr('15.518737'))[0]), flush=True)
print('no join at .52885/4096: %d bits ; 160-step blocks (Round 12 length) at .52885: %d bits   [%.0f s]' % (certified(Fr('.52885'), 4096, Fr('15.518737'), join=False)[0], certified(Fr('.52885'), 160, Fr('15.518737'), join=False)[0], time.time() - t0))
