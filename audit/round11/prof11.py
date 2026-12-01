# Independent check of the third (eleven-factor) profile for |h0 + h1 ln2 + h2 ln3|.
# Nothing is imported from the archive.  Exact rationals for all sign/count/integrality
# decisions; mpmath (200 digits) only for logarithms, with explicit slack.
from fractions import Fraction as Fr
from math import comb, lcm, gcd
from functools import reduce
import mpmath as mp, sys
mp.mp.dps = 120
FACT = [((1,-49),49793294),((1,-25),49996324),((1,0),49648058),((113,-1225),73104),
 ((61,-3066,25725),4682),((29,-245),44719),((201,-7938,60025),66782),((361,-9506,60025),54764),
 ((797,-35770,300125),40713),((17037,-1013467,15786575,-73530625),32423),
 ((8772985,-717127005,20644436666,-276995326650,1776279308125,-4413675765625),2670)]
if len(sys.argv) > 1 and sys.argv[1] == 'second':
    FACT = [((1,-49),49796316),((1,-25),49994925),((1,0),49660348),((121,-1225),13107),((113,-1225),65599),
     ((61,-3066,25725),10150),((29,-245),93769),((201,-7938,60025),75935),((361,-9506,60025),39545),((797,-35770,300125),62338)]
P = [list(reversed(p)) for p, w in FACT]            # ascending in t
NUM = [w for p, w in FACT]; DEN = 10**8
W = [Fr(w, DEN) for w in NUM]
DEG = sum(len(p) - 1 for p in P)
assert sum(w*(len(p) - 1) for p, w in zip(P, W)) == Fr(3, 2)
def pmul(a, b):
    r = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x*y
    return r
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pev(p, x):
    r = 0
    for c in reversed(p): r = r*x + c
    return r
def der(p): return [i*c for i, c in enumerate(p)][1:]
def pdivmod(a, b):
    a = [Fr(x) for x in a]; q = [Fr(0)]*max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        co = a[-1]/b[-1]; q[len(a) - len(b)] = co
        for i in range(len(b)): a[len(a) - len(b) + i] -= co*b[i]
        a.pop()
    while a and a[-1] == 0: a.pop()
    return q, a
def sturm(p):
    ch = [[Fr(x) for x in p], [Fr(x) for x in der(p)]]
    while True:
        _, r = pdivmod(ch[-2], ch[-1])
        if not r: break
        ch.append([-x for x in r])
    return ch
def changes(ch, x):
    v = [pev(f, x) for f in ch]; v = [y for y in v if y != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))
def nroots(ch, a, b): return changes(ch, Fr(a)) - changes(ch, Fr(b))   # roots in (a,b], squarefree input
# ---- 1. roots of the product: all real, simple, in [0,49]
Q = reduce(pmul, P, [1]); assert len(Q) - 1 == DEG
chQ = sturm(Q)
assert len(chQ[-1]) == 1, 'product not squarefree'
total = nroots(chQ, -10**9, 10**9); inside = nroots(chQ, Fr(-1, 10**9), 49)
print('product degree', DEG, '| distinct real roots', total, '| in [0,49]', inside, '| Q(0)=Q(49)=0:', pev(Q, 0) == 0 == pev(Q, 49))
assert total == DEG == inside
# x-roots are 35 +- sqrt(t) in [28,42]
# ---- 2. stationary polynomial T = prod P_i * [1 + (1225-t) sum w_i P_i'/P_i], scaled by DEN
T = [DEN*c for c in Q]
for i, w in enumerate(NUM):
    rest = reduce(pmul, [p for j, p in enumerate(P) if j != i], [1])
    T = padd(T, [w*c for c in pmul(pmul(rest, der(P[i])), [1225, -1])])
g = reduce(gcd, T); T = [c//g for c in T]
chT = sturm(T); assert len(chT[-1]) == 1
nst = nroots(chT, 0, 49); assert pev(T, 0) != 0 and pev(T, 49) != 0
print('stationary polynomial degree', len(T) - 1, '| roots in (0,49):', nst, '| real roots in all:', nroots(chT, -10**12, 10**12))
# isolate them
def isolate(ch, p, a, b, k):
    if k == 0: return []
    if k == 1:
        a, b = Fr(a), Fr(b)
        while b - a > Fr(1, 10**30):
            m = (a + b)/2
            if nroots(ch, a, m) == 1: b = m
            else: a = m
        return [(a, b)]
    m = (Fr(a) + Fr(b))/2; kl = nroots(ch, a, m)
    return isolate(ch, p, a, m, kl) + isolate(ch, p, m, b, k - kl)
st = isolate(chT, T, 0, 49, nst)
SLACK = mp.mpf(10)**-60
DMAX = [sum(abs(k*c)*49**(k - 1) for k, c in enumerate(p) if k) for p in P]   # sup |P_i'| on [0,49]
def absrange(i, l, u):
    mid = (l + u)/2; v = abs(pev(P[i], mid)); e = (u - l)/2*DMAX[i]
    return max(Fr(0), v - e), v + e
def lg(x): return mp.log(mp.mpf(x.numerator)/mp.mpf(x.denominator), 2)
def prof_hi(l, u): return sum(mp.mpf(w.numerator)/w.denominator*lg(absrange(i, l, u)[1]) for i, w in enumerate(W)) - lg(1225 - u) + SLACK
def prof_lo(l, u): return sum(mp.mpf(w.numerator)/w.denominator*lg(absrange(i, l, u)[0]) for i, w in enumerate(W)) - lg(1225 - l) - SLACK
peaks = [prof_hi(l, u) for l, u in st]
print('stationary points (t*1e6) and log2 G upper bounds:')
for (l, u), v in zip(st, peaks): print('   %10.0f  %s' % (float(l)*10**6, mp.nstr(v, 12)))
Umax = max(peaks); print('log2 U = max  =', mp.nstr(Umax, 14))
# roots of Q interlace the stationary points: one stationary point in each gap
rt = isolate(chQ, Q, Fr(-1, 10**9), 49, DEG)
order = sorted([(float(a), 'r') for a, b in rt] + [(float(a), 's') for a, b in st])
assert ''.join(k for _, k in order) == 'r' + 'sr'*nst, 'no interlacing'
print('roots and stationary points interlace: one maximum in each of the', nst, 'gaps')
# brute-force grid sanity
grid_max = max(float(sum(float(w)*mp.log(abs(pev(p, Fr(k, 20000))), 2) for p, w in zip(P, W)) - mp.log(1225 - k/20000, 2))
               for k in range(1, 49*20000) if all(pev(p, Fr(k, 20000)) != 0 for p in P)) if '--grid' in sys.argv else None
print('grid sup over 980k points:', grid_max)
# ---- 3. lower intervals
for c0 in ((9811031, 39033100) if len(P) == 11 else (10691180,)):
    rad = Fr(1, 10**8) if len(P) == 11 else Fr(1, 10**6)
    l, u = Fr(c0, 10**6) - rad, Fr(c0, 10**6) + rad
    lo = prof_lo(l, u)
    mins = [absrange(i, l, u)[0] for i in range(len(P))]
    zlo = -sum(2*lg(min(Fr(1), m)) for m in mins)
    bits = mp.ceil(zlo) + mp.ceil(mp.log(14*1225/(u - l), 2))
    print('lower interval', float(l), float(u), 'log2 u >', mp.nstr(lo, 14), '| small-factor loss', mp.nstr(zlo, 5), '| total lower loss bits', int(bits))
# ---- 4. rounding constants
def supabs(p):
    # max |p| on [0,49]: endpoints and critical points (derivative roots isolated by Sturm)
    cand = [abs(pev(p, Fr(0))), abs(pev(p, Fr(49)))]
    d = der(p)
    if len(d) > 1:
        chd = sturm(d)
        if len(chd[-1]) == 1:
            for a, b in isolate(chd, d, 0, 49, nroots(chd, 0, 49)):
                cand.append(abs(pev(p, (a + b)/2)) + (b - a)*sum(abs(k*c)*49**(k - 1) for k, c in enumerate(p) if k))
        else:
            cand.append(sum(abs(c)*49**k for k, c in enumerate(p)))
    return max(cand)
EU = sum(2*lg(max(Fr(1), supabs(p))) for p in P)
print('upper integral rounding loss  sum 2 log2 max(1,sup|P_i|) =', mp.nstr(EU, 8))
R = Fr('25.212'); tR = (35 + R)**2
logB = sum(mp.mpf(w.numerator)/w.denominator*lg(pev(p, tR)) for p, w in zip(P, W)) - lg(R*(70 + R)) + SLACK
Ecoef = sum(2*lg(max(Fr(1), pev(p, tR))) for p in P)
assert all(pev(p, tR) > 0 for p in P) and R*R < 70*28 and R < 28
print('Cauchy circle R = 25.212: log2 B <', mp.nstr(logB, 13), '| coefficient rounding E =', mp.nstr(Ecoef, 8))
# is R near the optimum?  (any R<28 is valid; this only shows no accidental gain is being claimed)
best = min((float(sum(float(w)*mp.log(pev(p, (35 + Fr(r, 1000))**2), 2) for p, w in zip(P, W)) - mp.log(Fr(r, 1000)*(70 + Fr(r, 1000)), 2)), r) for r in range(24000, 27000, 4))
print('   scan of R in [24,27]: minimum log2 B %.9f at R = %.3f' % (best[0], best[1]/1000))
# ---- 5. prime contents
def as_x(p):
    tot = [0]; term = [1]
    for c in p:
        tot = padd(tot, [c*v for v in term]); term = pmul(term, [1225, -70, 1])
    return tot
def vp(n, p):
    if n == 0: return 10**9
    a = 0
    while n % p == 0: a += 1; n //= p
    return a
PR = (2, 3, 5, 7); RS = (3, 1, 1, 1); US = (4, 1, 2, 2)
CONT = [[min(vp(c, p) + r*i for i, c in enumerate(as_x(poly))) for poly in P] for p, r in zip(PR, RS)]
for p, row in zip(PR, CONT): print('   v_i,%d =' % p, row)
rate = sum(max(Fr(0), u - sum(w*v for w, v in zip(W, row)))*0 for row, u in zip(CONT, US))
crate = sum(mp.mpf(1)*float(0) for _ in ())  # placeholder
cr = mp.mpf(0)
for p, row, u in zip(PR, CONT, US):
    ex = max(Fr(0), u - sum(w*v for w, v in zip(W, row)))
    cr += mp.mpf(ex.numerator)/ex.denominator*mp.log(p, 2)
    print('   prime', p, 'residual exponent per n:', float(ex))
cr += SLACK
print('arithmetic rate c <', mp.nstr(cr, 12))
import pickle
pickle.dump(dict(U=Umax, logB=logB, c=cr, EU=EU, E=Ecoef, DEG=DEG, P=P, NUM=NUM, CONT=CONT), open('prof_%d.pkl' % len(P), 'wb'))
