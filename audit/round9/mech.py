# Mechanism test of the two-case argument on real data: convergents of log2(3), moderate odd n, exact triples.
import io, contextlib
from fractions import Fraction as Fr
import mpmath as mp
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import sym
mp.mp.dps = 400
th = mp.log(3)/mp.log(2)
# convergents k/m of theta, plus neighbours
conv = []; p0, p1, q0, q1 = 0, 1, 1, 0; x = th
for _ in range(60):
    a = int(mp.floor(x)); p0, p1 = p1, a*p1 + p0; q0, q1 = q1, a*q1 + q0
    conv.append((p1, q1)); x = 1/(x - a)
tests = n0 = nn = 0; worst = mp.mpf(10)**9
for n in (5, 7, 9, 11, 13, 15, 17, 19, 21):
    Ca1, N1, N2, a, C = sym.triple(n)
    Ca1, N1, N2 = int(Ca1), int(N1), int(N2)
    CI = Ca1*mp.log(mp.mpf(4)/3) + N1; CJ = Ca1*mp.log(mp.mpf(9)/8) + N2
    assert CI > 0 > CJ
    for (k, m) in conv:
        for dk in (-1, 0, 1):
            kk = k + dk; u, v = 2*kk - 3*m, 2*m - kk
            if not (8*u >= m and v >= 0): continue
            E = u*CI - v*CJ
            if not (0 < E < mp.mpf(1)/2): continue
            Lam = kk*mp.log(2) - m*mp.log(3)
            N = u*N1 - v*N2
            assert abs(E - (Ca1*Lam + N)) < mp.mpf(10)**-150, mp.nstr(abs(E - (Ca1*Lam + N)), 5)
            tests += 1
            if N != 0:
                assert abs(Ca1*Lam) > mp.mpf(1)/2; nn += 1
                worst = min(worst, abs(Ca1*Lam)*2)
            else:
                assert abs(Ca1*Lam) >= u*CI; n0 += 1
print("pairs (n; k,m) with 0 < E < 1/2:", tests, "| N != 0:", nn, "| N = 0:", n0, "| min |C a1 Lambda|/(1/2) in the N != 0 case: %s" % mp.nstr(worst, 5))
