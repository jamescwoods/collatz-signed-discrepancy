import numpy as np, mpmath as mp
from fractions import Fraction as Fr
def sj(D, j, xi):
    x = np.pi*j*xi
    with np.errstate(divide='ignore', invalid='ignore'):
        v = (np.sin(D*x)/(D*np.sin(x)))**2
    return np.where(np.abs(np.sin(x)) < 1e-13, 1.0, v)
def parts(D, xi):
    a, b, c, d, e, h = (sj(D, j, xi) for j in range(1, 7))
    A = 1 - a*a - d*d - e*e + 2*a*d*e
    C = b*(a - c)**2 + (h - b)*(c*c - b*d)
    return A - C, (a, b, c, d, e, h)
for D in (4, 6, 8, 12, 16, 32, 64, 512, 32768):
    best = -9; arg = None
    pts = sorted({Fr(a, q) for q in range(1, 13) for a in range(0, q + 1)})
    for cpt in pts:
        for scale in (1.0, 8.0):
            xi = float(cpt) + np.linspace(-40, 40, 400001)/(D*scale)
            g, s = parts(D, xi)
            i = int(np.argmax(g))
            if g[i] > best: best = float(g[i]); arg = (str(cpt), float(xi[i]), [float(v[i]) for v in s])
    xi = np.linspace(0, 0.5, 4000001); g, s = parts(D, xi); i = int(np.argmax(g))
    if g[i] > best: best = float(g[i]); arg = ("grid", float(xi[i]), [float(v[i]) for v in s])
    print("D=%6d  max of (A-C) = 1 %+.3e   at xi=%.9f near %s  s=(%s)" % (D, best - 1, arg[1], arg[0], ", ".join("%.4f" % v for v in arg[2])))
