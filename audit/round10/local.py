# Independent checks: witness quadruple, temporal arc, 3-adic window separation, convex rounding, van der Corput sums (my own code).
import numpy as np, math
import mpmath as mp
from math import gcd
mp.mp.dps = 60
m, k = 15601, 24727
th = mp.log(3, 2)
print("|k/m - theta| * m^2 = %.4f (<= 1 needed)" % float(abs(mp.mpf(k)/m - th)*m*m))
f = lambda i: mp.mpf(2)**(-mp.mpf(i)/m)
i, j, u, v = 6071, 14084, 7707, 11937
gap = abs(f(i) + f(j) - f(u) - f(v))
print("witness (6071,14084 | 7707,11937): m^2 * gap = %.9f  (claimed between .971646 and .971647)" % float(gap*m*m))
kinv = pow(k, -1, m)
times = sorted((r*kinv) % m for r in (i, j, u, v))
gaps = [(b - a) % m for a, b in zip(times, times[1:] + times[:1])]
print("temporal positions %s ; shortest circular arc containing all four: %d" % (times, m - max(gaps)))
# both orientations of the rank progression give the same diameter
times2 = sorted((-r*kinv) % m for r in (i, j, u, v)); g2 = [(b - a) % m for a, b in zip(times2, times2[1:] + times2[:1])]
assert m - max(g2) == m - max(gaps)
# ---- window separation ----
def safe_h(m):
    h = 0
    while h + 1 < m and 3**(h+1)*(16*(h+1) + 2) < m*m: h += 1
    return h
def window_min_gap(m, k, h):
    fv = np.array([float(mp.mpf(2)**(-mp.mpf(r)/m)) for r in range(m)])
    starts = np.arange(m)
    R = (starts[:, None] + np.arange(h+1)[None, :]*k) % m            # ranks r_t
    V = fv[R]
    iu = np.triu_indices(h+1)                                          # unordered pairs with repetition
    Sm = V[:, iu[0]] + V[:, iu[1]]
    Sm.sort(axis=1)
    return float(np.min(np.diff(Sm, axis=1)))*m*m
for (mm, kk) in ((41, 65), (53, 84), (306, 485), (665, 1054), (15601, 24727)):
    assert abs(mp.mpf(kk)/mm - th)*mm*mm <= 1 and gcd(mm, kk) == 1
    h = safe_h(mm); g = window_min_gap(mm, kk, h)
    bound = (0.5*3.0**(-h) - 8*h/mm**2)*mm*mm
    print("m = %5d, k = %5d: h = %2d (window of %2d ranks) min gap over all %d windows = %.1f m^-2 ; proved lower bound %.1f m^-2 ; next h fails the hypothesis: %s" % (
        mm, kk, h, h+1, mm, g, bound, 3**(h+1)*(16*(h+1)+2) >= mm*mm))
    assert g > 1
# does separation actually fail for longer windows at m = 15601?
for h in (13, 20, 40, 80):
    print("   m = 15601, window of %d ranks: min gap %.4f m^-2" % (h+1, window_min_gap(15601, 24727, h)))
# model identity f_{r_t} = f_i a_t exp(-t eps), a_t = 2^floor((i+tk)/m)/3^t
eps = mp.mpf(k)/m*mp.log(2) - mp.log(3)
for i0 in (0, 1, 777, 15600):
    for t in (0, 1, 5, 12):
        r = (i0 + t*k) % m
        a = mp.mpf(2)**((i0 + t*k)//m)/mp.mpf(3)**t
        assert abs(f(r) - f(i0)*a*mp.e**(-t*eps)) < mp.mpf(10)**-50
print("model identity verified; eps*m^2 = %.4f" % float(eps*m*m))
# ---- convex rounding a_i = floor(16 m^2 f_i) ----
bad = 0
for mm in list(range(2, 400)) + [1000, 4096, 15601, 50000]:
    a = [int(mp.floor(16*mm*mm*mp.mpf(2)**(-mp.mpf(r)/mm))) for r in range(mm)]
    rev = a[::-1]
    d = [y - x for x, y in zip(rev, rev[1:])]
    if not (all(x > 0 for x in d) and all(y > x for x, y in zip(d, d[1:]))): bad += 1
print("reversed lists floor(16 m^2 2^(-i/m)) strictly increasing with strictly increasing gaps for all tested m: %s ; 8 (ln 2)^2 = %.4f > 2" % (bad == 0, 8*math.log(2)**2))
# ---- van der Corput: |S_h| = |sum_d e(h m G(d/m))| <= C sqrt(h m) ----
worst = 0
for mm in (500, 2000, 8000, 15601, 40000):
    d = np.arange(mm)
    G = np.log2(1 + 2.0**(-d/mm))
    for h in range(1, int(mm**0.5) + 1):
        Sh = abs(np.exp(2j*np.pi*((h*mm*G) % 1.0)).sum())
        worst = max(worst, Sh/math.sqrt(h*mm))
print("max |S_h| / sqrt(h m) over m in {500, 2000, 8000, 15601, 40000}, 1 <= h <= sqrt(m): %.3f" % worst)
# second derivative bounds of G
xs = np.linspace(0, 1, 100001); uu = 2.0**(-xs); G2 = math.log(2)*uu/(1+uu)**2
print("G'' in [%.4f, %.4f] subset of [1/8, 1/4]" % (G2.min(), G2.max()))
# ---- Hessian of Phi(u,v) = -log2(1 + 2^-u - 2^-v) ----
def Phi(u_, v_): return -mp.log(1 + mp.mpf(2)**(-u_) - mp.mpf(2)**(-v_), 2)
mx = 0
for (u_, v_) in ((0.3, 0.7), (-0.5, 0.2), (0.9, -0.9), (0.0, 0.0), (-0.99, 0.99), (0.5, 0.5)):
    S_ = 1 + 2.0**(-u_) - 2.0**(-v_)
    if S_ < 0.3: continue
    H11 = mp.diff(Phi, (u_, v_), (2, 0)); H22 = mp.diff(Phi, (u_, v_), (0, 2)); H12 = mp.diff(Phi, (u_, v_), (1, 1))
    det = H11*H22 - H12**2; formula = -(mp.log(2)**2)*mp.mpf(2)**(-u_-v_)/mp.mpf(S_)**3
    mx = max(mx, abs(det - formula))
print("Hessian determinant equals -(ln 2)^2 2^(-u-v)/S^3 at sample points (max error %.1e)" % float(mx))
