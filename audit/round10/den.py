# Independent check of the effective denominator certificate (my own LP by vertex enumeration; nothing imported from the archive).
from fractions import Fraction as Fr
from itertools import combinations
import mpmath as mp
mp.mp.dps = 50
D = R = B = 1 << 15; J = 1 << 90
TH = Fr('1.5849625'); CAP = Fr('5.132')
th = mp.log(3, 2); assert mp.mpf(TH.numerator)/TH.denominator < th < mp.mpf(8)/5
# --- Gibbs charges at D = 32768 with the mixed cubic cost ---
costs = [Fr(1), 2*Fr(D, D-1), 4*Fr(D, D-1)**2, max(Fr(6*D*D, (D-1)*(D-2)), Fr(6*D, D-3))]
H = {1: Fr(1), 2: Fr('1.812'), 3: Fr('2.449'), 4: Fr('2.898')}
for r, n, t in ((2, 3, '0.87169'), (3, 7, '0.93265'), (4, 13, '0.96232')):
    tt = mp.mpf(t); kk = sum(costs[:r]); kk = mp.mpf(kk.numerator)/kk.denominator
    h = mp.log(2*sum(tt**(x*x) for x in range(1, n+1, 2)), 2) + kk*mp.log(1/tt, 2)
    print("r=%d: Gibbs charge %s <= %s ; total energy %s" % (r, mp.nstr(h, 10), float(H[r]), mp.nstr(kk, 10)))
    assert h < mp.mpf(H[r].numerator)/H[r].denominator
def check(G):
    # bulk reductions (log2 M = n >= 32 J)
    a1 = (G + Fr(514, 3200) + Fr(1, 1000))/TH + Fr(1, 100)             # m < 2^J : B_m <= 1
    a2 = (G + CAP/2 + Fr(1, 1000))*Fr(334, 1000)/TH + Fr(1, 100)       # m >= 2^J, M >= m^2
    assert a1 < 1 and a2 < 1
    # loss budget
    lost = Fr(6*D*B**4, J) + 6*(Fr(1, B) + Fr(1, R))*2*G
    total = Fr(8, 5)*(lost + Fr(1, 10**8)) + (CAP + 2*G)*H[4]*Fr(1, 10**8) + Fr(30, J)
    assert total < Fr(2, 1000)
    return float(a1), float(a2), float(Fr(6*D*B**4, J)), float(6*(Fr(1, B) + Fr(1, R))*2*G), float(total)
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
def lines(lo, hi, mixed=True):
    out = [(Fr(1), Fr(0), Fr(1), 1)]
    for r in (2, 3, 4):
        if lo < r: continue
        out.append((Fr(r), Fr(0), Fr(1), r) if lo >= r+1 else (Fr(-1), Fr(1), Fr(1), r))
    if mixed and lo == Fr(17, 4): out.append((Fr(2, 3), Fr(2, 3), Fr(1, 3), 4))
    return out
def minimax(lo, hi, G, mixed=True):
    fs = [(TH*pc - H[r]/3, TH*vc - G*H[r]/3, TH*c - G*H[r]/3) for c, pc, vc, r in lines(lo, hi, mixed)]
    cons = [((a, b, Fr(-1)), -c0) for a, b, c0 in fs]
    cons += [((Fr(1), Fr(0), Fr(0)), hi), ((Fr(-1), Fr(0), Fr(0)), -lo), ((Fr(0), Fr(1), Fr(0)), Fr(1)), ((Fr(0), Fr(-1), Fr(0)), Fr(0))]
    best = None
    for trip in combinations(range(len(cons)), 3):
        sol = solve3([list(cons[i][0]) for i in trip], [cons[i][1] for i in trip])
        if sol is None: continue
        p, v, s = sol
        if all(a*p + b*v + c*s <= r_ for (a, b, c), r_ in cons) and (best is None or s < best[0]): best = (s, p, v)
    return best
cuts = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(17, 4), Fr('4.9'), Fr(5), CAP]
for G in (Fr(27, 20), Fr(1353, 1000)):
    a1, a2, l1, l2, tot = check(G)
    print("gamma = %s: bulk tests %.4f, %.4f (< 1); loss terms 6DB^4/J = %.6f, 6(1/B+1/R)*2gamma = %.6f; total normalised loss %.6f (< .002)" % (G, a1, a2, l1, l2, tot))
    res = [minimax(lo, hi, G) for lo, hi in zip(cuts, cuts[1:])]
    print("   strip surpluses:", ["%.6f" % float(r[0]) for r in res])
    s, p, v = min(res)
    print("   smallest %.6f at p = %.5f, v = %.5f ; net of the .002 loss: %.6f" % (float(s), float(p), float(v), float(s) - 0.002))
def worst(G, mixed=True): return min(minimax(lo, hi, G, mixed)[0] for lo, hi in zip(cuts, cuts[1:]))
lo, hi = 130000, 150000
while hi - lo > 1:
    mid = (lo+hi)//2
    if worst(Fr(mid, 10**5)) > Fr(2, 1000): lo = mid
    else: hi = mid
print("largest gamma (1e-5 grid) whose smallest surplus still exceeds the .002 loss: %.5f" % (lo/10**5))
lo, hi = 120000, 150000
while hi - lo > 1:
    mid = (lo+hi)//2
    if worst(Fr(mid, 10**5), mixed=False) > Fr(2, 1000): lo = mid
    else: hi = mid
print("   without the two-return line: %.5f" % (lo/10**5))
# threshold arithmetic
print("2^(-2^96) M^gamma < 1 for all M < 2^(2^95): needs gamma*2^95 < 2^96, i.e. gamma < 2:", Fr(1353, 1000) < 2)
# trimming and constant-loss claims at j = J
assert 50000 + 4*(90 + 6) < J//10**8 and 60 + 91 + 30 + 1 < J//2 and 60 + 30 + 1 < J//30
print("constant losses (50000 + 4 log2(64j) bits) are below 1e-8 j at j = 2^90: ratio %.2e" % ((50000 + 4*96)/J))
