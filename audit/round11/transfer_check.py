# Independent evaluation of the legal-excess transfer pressure (my own code, float64/numpy; a numerical
# cross-check of the certified ceiling .100970 and of the seam and cap lemmas, not a certificate).
import numpy as np, math, itertools
from fractions import Fraction as Fr
th = math.log2(3); c = 2 - th
def F(N, lam, grid=40000, emax=7, c=c, phases=None):
    x = (np.arange(grid) + 0.5)/grid if phases is None else phases
    E = np.arange(emax + 1)
    def wts(x):
        w = np.exp2(-lam*np.exp2(x)[:, None]*(np.exp2(E)[None, :] - 1))
        # fold the infinite tail e > emax into the last letter (upper bound)
        w[:, -1] /= (1 - np.exp2(-lam*np.exp2(emax + 1)))
        return w
    Z = wts(x); logacc = np.zeros(len(x))
    for t in range(1, N):
        wrap = (x + c >= 1); x = (x + c) % 1.0
        cs = np.cumsum(Z, axis=1)
        # d=1 (wrap): predecessors e <= e' ; d=2: predecessors e <= e'+1
        pred1 = cs
        pred2 = np.concatenate([cs[:, 1:], cs[:, -1:]], axis=1)
        Z = np.where(wrap[:, None], pred1, pred2)*wts(x)
        s = Z.sum(axis=1); Z /= s[:, None]; logacc += np.log2(s)
    return float(np.mean(logacc + np.log2(Z.sum(axis=1))))
lam = 2.5
U = 2**-lam + 2**(-3*lam)/(1 - 2**(-4*lam)); s = -math.log2(1 - U)
print('single-end activity U = %.6f, seam s = -log2(1-U) = %.6f (certified < .290528)' % (U, s))
f128 = F(128, lam)
print('F(128)/128 at lambda = 5/2, continuum rotation by 2 - theta: %.6f   (certified ceiling .100970)' % (f128/128))
for N in (16, 64, 128, 512, 2048):
    print('   F(%d)/%d = %.6f' % (N, N, F(N, lam, grid=20000)/N))
P = (F(4096, lam, grid=8000) - F(2048, lam, grid=8000))/2048
print('limiting pressure (slope between N=2048 and 4096): %.6f' % P)
# sensitivity to the rotation number within +-2e-9 and to emax
print('   rotation c +- 2e-9: %.7f %.7f ; emax=4: %.7f' % (F(128, lam, c=c - 2e-9)/128, F(128, lam, c=c + 2e-9)/128, F(128, lam, emax=4)/128))
# ---- consequences
for name, r, H in (('finite range, H=64, r=.314', .314, 64), ('tail (old form), H=16384, r=.3088', .3088, 16384), ('tail (new form), H=16384, r=.30988', .30988, 16384)):
    k = lam*2**(1/H)
    print('%-36s intercept (r-.100970)/(lam 2^(1/H)) = %.6f ; slope r/(lam 2^(1/H)) = %.6f ; with my F(128)/128: %.6f' % (name, (r - .100970)/k, r/k, (r - f128/128)/k))
# ---- how good is lambda = 5/2 ?  maximize (r - P(lam))/lam with the true pressure at N=128
best = max(((.30988 - F(128, l, grid=8000)/128)/l, l) for l in np.arange(1.6, 3.6, 0.1))
print('scan of lambda: best intercept at r=.30988 is %.6f at lambda = %.1f (paper uses 5/2)' % best)
# ---- brute-force checks of the seam inequality and of the cap-at-2 domination on short windows
def brute(ph, ds, lam, top):
    tot = 0.0
    for word in itertools.product(range(top + 1), repeat=len(ph)):
        if any(d + v - u < 1 for d, u, v in zip(ds, word, word[1:])): continue
        tot += math.prod(2**(-lam*2**p*(2**e - 1)) for p, e in zip(ph, word))
    return tot
rng = np.random.default_rng(3); worst_lo = 9; worst_hi = 0; capok = True
for trial in range(300):
    x0 = rng.random(); n = int(rng.integers(2, 7)); cc = c
    ph = [(x0 + t*cc) % 1 for t in range(n)]; ds = [1 if ph[t] + cc >= 1 else 2 for t in range(n - 1)]
    whole = brute(ph, ds, lam, 4)
    cut = int(rng.integers(1, n)); a = brute(ph[:cut], ds[:cut - 1], lam, 4); b = brute(ph[cut:], ds[cut:], lam, 4)
    worst_lo = min(worst_lo, whole/(a*b)); worst_hi = max(worst_hi, whole/(a*b))
    # cap at symbol 2
    cap = 0.0
    for word in itertools.product(range(3), repeat=n):
        ok = True
        for d, u, v in zip(ds, word, word[1:]):
            if d == 1 and u > v: ok = False
            if d == 2 and u > v + 1: ok = False
        if not ok: continue
        z = 1.0
        for p, e in zip(ph, word):
            z *= 2**(-3*lam*2**p)/(1 - 2**(-4*lam)) if e == 2 else 2**(-lam*2**p*(2**e - 1))
        cap += z
    capok &= cap >= whole*(1 - 1e-12)
print('seam: min Z_VW/(Z_V Z_W) = %.5f (>= 1-U = %.5f), max = %.5f (<= 1) ; capped transfer dominates brute force: %s' % (worst_lo, 1 - U, worst_hi, capok))
