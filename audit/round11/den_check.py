# Independent replay of the effective rational-denominator rows of payoff11 (my own exact LP by vertex
# enumeration, adapted from my Round 10 audit script; nothing imported from the archive).
from fractions import Fraction as Fr
from itertools import combinations
import mpmath as mp
mp.mp.dps = 50
D = 1 << 15; R = B = 1 << 21; JR = 1 << 140
TH = Fr('1.5849625'); assert mp.mpf(TH.numerator)/TH.denominator < mp.log(3, 2)
# Gibbs charges (my own evaluation at the stated trials)
kap = [Fr(1), Fr(2*D, D-1), Fr(4*D*D, (D-1)**2), Fr(6*D*D, (D-1)*(D-2))]
kmix = [Fr(1), Fr(2*D, D-1), Fr(4*D*D, (D-1)**2), Fr(6*D, D-3)]
H0 = {1: Fr(1), 2: Fr('1.811291'), 3: Fr('2.447785'), 4: Fr('2.897241') + Fr(1, 10**5)}
for r, n, t in ((2, 3, '0.87169'), (3, 7, '0.93265'), (4, 13, '0.96232')):
    tt = mp.mpf(t)
    for name, kk in (('ordinary', sum(kap[:r])), ('mixed', sum(kmix[:r]))):
        if name == 'mixed' and r < 4: continue
        k = mp.mpf(kk.numerator)/kk.denominator
        h = mp.log(2*sum(tt**(x*x) for x in range(1, n+1, 2)), 2) + k*mp.log(1/tt, 2)
        print('r=%d %-8s Gibbs charge %s <= %s' % (r, name, mp.nstr(h, 10), float(H0[r])))
        assert h < mp.mpf(H0[r].numerator)/H0[r].denominator
disc = Fr('0.0010787'); f2 = Fr('.162')
th_hi = Fr(int(mp.floor(mp.log(3, 2)*10**30)) + 1, 10**30)
assert Fr(1, 3) - (2*th_hi - 3) - Fr(1, 10**6) > f2
print('lag-2 density at span 4/3: 1/3 - (2 theta - 3) = %.6f > .162' % float(Fr(1, 3) - (2*th_hi - 3)))
def solve3(M, rhs):
    def det(m): return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    d = det(M)
    if d == 0: return None
    out = []
    for c in range(3):
        Mc = [row[:] for row in M]
        for r_ in range(3): Mc[r_][c] = rhs[r_]
        out.append(det(Mc)/d)
    return out
def lines(lo, mixed=True):
    out = [(Fr(1), Fr(0), Fr(1), 1, 'ord')]
    for r in (2, 3, 4):
        if lo < r: continue
        out.append((Fr(r), Fr(0), Fr(1), r, 'ord') if lo >= r+1 else (Fr(-1), Fr(1), Fr(1), r, 'ord'))
    if mixed and lo == Fr(17, 4): out.append((Fr(2, 3), Fr(2, 3), Fr(1, 3), 4, 'mix'))
    return out
def minimax(lo, hi, G, Hord, Hmix, mixed=True):
    fs = []
    for c, pc, vc, r, kind in lines(lo, mixed):
        hh = (Hmix if kind == 'mix' else Hord[r])
        fs.append((TH*pc - hh/3, TH*vc - G*hh/3, TH*c - G*hh/3))
    cons = [((a, b, Fr(-1)), -c0) for a, b, c0 in fs]
    cons += [((Fr(1), Fr(0), Fr(0)), hi), ((Fr(-1), Fr(0), Fr(0)), -lo), ((Fr(0), Fr(1), Fr(0)), Fr(1)), ((Fr(0), Fr(-1), Fr(0)), Fr(0))]
    best = None
    for trip in combinations(range(len(cons)), 3):
        sol = solve3([list(cons[i][0]) for i in trip], [cons[i][1] for i in trip])
        if sol is None: continue
        p, v, s = sol
        if all(a*p + b*v + c*s <= r_ for (a, b, c), r_ in cons) and (best is None or s < best[0]): best = (s, p, v)
    return best
def surplus(G, cap, variant):
    Hord = dict(H0); Hmix = H0[4]
    if variant in ('both', 'ordinary only'): Hord[4] = H0[4] - 3*f2*disc
    if variant == 'both': Hmix = H0[4] - 3*f2*disc
    cuts = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(17, 4), Fr('4.9'), Fr(5), cap]
    return [minimax(lo, hi, G, Hord, Hmix) for lo, hi in zip(cuts, cuts[1:])]
def loss(G, cap):
    prime = Fr(6*D*B**4, JR) + 6*(Fr(1, B) + Fr(1, R))*2*G
    return Fr(8, 5)*(prime + Fr(1, 10**8)) + (cap + 2*G)*Fr(29, 10)*Fr(1, 10**8) + Fr(40, JR)
CAP = Fr('5.114181')
for G in ('1.359', '1.3595', '1.35957', '1.3596', '1.35962'):
    res = surplus(Fr(G), CAP, 'both'); L = loss(Fr(G), CAP)
    print('gamma %-8s raw surpluses (1e-6): %s ; loss %.2f ; binding strip vertex p=%.5f v=%.5f' % (G, [int(r[0]*10**6) for r in res], float(L*10**6), float(min(res)[1]), float(min(res)[2])))
    a1 = (Fr(G) + Fr(514, 3200) + Fr(1, 1000))/TH + Fr(1, 100); a2 = (Fr(G) + CAP/2 + Fr(1, 1000))*Fr(334, 1000)/TH + Fr(1, 100)
    assert a1 < 1 and a2 < 1 and L < Fr(28, 10**6)
def maxG(cap, variant):
    lo, hi = 1300000, 1400000
    while hi - lo > 1:
        mid = (lo + hi)//2; G = Fr(mid, 10**6)
        if min(surplus(G, cap, variant))[0] > loss(G, cap): lo = mid
        else: hi = mid
    return lo/10**6
for variant in ('both', 'ordinary only', 'none'):
    print('largest gamma (1e-6 grid), lag-2 discount applied to %-14s: cap 5.114181 -> %.6f ; cap 5.1145 -> %.6f ; cap 5.132 -> %.6f' % (variant, maxG(CAP, variant), maxG(Fr('5.1145'), variant), maxG(Fr('5.132'), variant)))
print('loss terms at gamma 1.35957: 6DB^4/J_R = %.3e ; 12 gamma (1/B+1/R) = %.3e' % (float(Fr(6*D*B**4, JR)), float(6*(Fr(1, B) + Fr(1, R))*2*Fr('1.35957'))))
print('onset: 1.35957*32*J_R < 2^146:', Fr('1.35957')*32*JR < 2**146, '; 32 J_R = 2^145')
assert 110 + JR.bit_length() + 31 < JR//2 and 110 + 31 < JR//30 and (4*(JR.bit_length() + 8) + 200000) < Fr(1, 10**8)*JR
