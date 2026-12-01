# Uniform-in-frequency second moments of the block families, and the finite-cell (zero-padded) inequality.
import itertools, math, random
import numpy as np
random.seed(5); rng = np.random.default_rng(5)
xis = np.concatenate([np.linspace(0, 0.5, 4001), np.array([a/q for q in range(1, 13) for a in range(q + 1)]),
                      np.array([a/q + s/50 for q in (1, 2, 3, 4, 6) for a in range(q) for s in np.linspace(-1, 1, 41)])])
Z = np.exp(2j*np.pi*xis)
def kernel_from_binomials(pairs):
    """coefficient dict of prod (z^u - z^v)"""
    k = {0: 1}
    for u, v in pairs:
        nk = {}
        for e, c in k.items():
            nk[e + u] = nk.get(e + u, 0) + c; nk[e + v] = nk.get(e + v, 0) - c
        k = {e: c for e, c in nk.items() if c}
    return k
def vandermonde(us): return kernel_from_binomials([(us[j], us[i]) for i in range(len(us)) for j in range(i + 1, len(us))])
def signed_det(Us):
    t = len(Us); pairs = [(U, -U) for U in Us]
    for i in range(t):
        for j in range(i + 1, t): pairs += [(Us[j], Us[i]), (0, -Us[i] - Us[j])]
    return kernel_from_binomials(pairs)
def g2(Us):
    U1, U2, U3 = Us
    return kernel_from_binomials([(U1, U2), (U1, U3), (U2, U3), (2*U1, U2 + U3), (2*U2, U1 + U3), (2*U3, U1 + U2)])
def spectrum(kern):
    if not kern: return np.zeros(len(Z))
    return np.abs(sum(c*Z**e for e, c in kern.items()))**2
print("sup over frequency of the conditional second moment, by full enumeration of the shift law, against the claimed cost")
# ordinary determinants
for t, D in ((2, 9), (3, 9), (4, 8), (5, 7)):
    acc = np.zeros(len(Z)); n = 0; maxterms = 0
    for us in itertools.permutations(range(D), t):
        k = vandermonde(us); acc += spectrum(k); n += 1; maxterms = max(maxterms, sum(abs(c) for c in k.values()))
    cost = math.factorial(t)*D**t/math.prod(D - i for i in range(t))
    print("   ordinary t=%d D=%d: sup = %.4f  claimed %.4f  | l1 norm <= %d (t! = %d)" % (t, D, (acc/n).max(), cost, maxterms, math.factorial(t)))
    assert (acc/n).max() <= cost + 1e-9 and maxterms <= math.factorial(t)
# signed determinants, U = A - B triangular, conditioned on nonzero and distinct absolute values
for t, D in ((1, 8), (2, 9), (3, 12)):
    acc = np.zeros(len(Z)); wtot = 0.0; maxterms = 0; pgood = 0.0
    tri = {u: D - abs(u) for u in range(1 - D, D)}
    for Us in itertools.product(range(1 - D, D), repeat=t):
        wgt = math.prod(tri[u] for u in Us)/D**(2*t)
        if 0 in Us or len({abs(u) for u in Us}) < t: continue
        k = signed_det(Us); acc += wgt*spectrum(k); pgood += wgt; maxterms = max(maxterms, sum(abs(c) for c in k.values()))
    cost = 2**t*math.factorial(t)/(1 - t*t/D)
    print("   signed  t=%d D=%d: sup = %.4f  claimed %.4f  | P(kept) = %.4f >= %.4f | l1 norm <= %d (2^t t! = %d)" % (t, D, (acc/pgood).max(), cost, pgood, 1 - t*t/D, maxterms, 2**t*math.factorial(t)))
    assert (acc/pgood).max() <= cost + 1e-9 and pgood >= 1 - t*t/D - 1e-12
# the order-six block at D = 32, 33 (triangular law, conditioned on the six spacings nonzero)
for D in (32, 33):
    sub = np.concatenate([np.linspace(0, 0.5, 301), np.array([a/q + s/(D*4) for q in (1, 2, 3, 4, 5, 6) for a in range(q) for s in range(-12, 13)])])
    Zs = np.exp(2j*np.pi*sub)
    us = np.arange(1 - D, D); wt = (D - np.abs(us))/D**2
    U1, U2, U3 = np.meshgrid(us, us, us, indexing='ij'); W = wt[:, None, None]*wt[None, :, None]*wt[None, None, :]
    goodmask = (U1 != U2) & (U1 != U3) & (U2 != U3) & (2*U1 != U2 + U3) & (2*U2 != U1 + U3) & (2*U3 != U1 + U2)
    pg = float((W*goodmask).sum())
    mono = g2((1, 0, 0))  # dummy call to get exponent structure is not linear; build symbolic monomials instead
    # monomials of Q in (U1,U2,U3): alt(6,2,1) - alt(5,4,0)
    def alt(ex):
        out = []
        for perm in itertools.permutations(range(3)):
            sign = 1
            for a in range(3):
                for b in range(a + 1, 3):
                    if perm[a] > perm[b]: sign = -sign
            out.append((tuple(ex[perm[i]] for i in range(3)), sign))
        return out
    monos = alt((6, 2, 1)) + [(e, -s) for e, s in alt((5, 4, 0))]
    sup = 0.0
    for z in Zs:
        val = sum(s*z**(e[0]*U1 + e[1]*U2 + e[2]*U3) for e, s in monos)
        m2 = float((W*np.abs(val)**2).sum())            # bad triples contribute zero automatically
        sup = max(sup, m2/pg)
    print("   order-six D=%d: sup of conditional second moment over %d frequencies = %.4f ; 12(D+11)/(D-6) = %.4f ; 13D/(D-6) = %.4f ; P(kept) = %.4f >= %.4f"
          % (D, len(Zs), sup, 12*(D + 11)/(D - 6), 13*D/(D - 6), pg, 1 - 6/D))
    assert sup <= 12*(D + 11)/(D - 6) and pg >= 1 - 6/D
# ---- finite cells: n' Var(A | cell) <= cost * sum_cell (f - c)^2, exact over shifts and retained centers
print("finite-cell inequality, exact enumeration over shifts and retained centers (ratio must be <= 1)")
def cell_test(kernels_with_weights, shift_max, cost, masks, label):
    worst = 0.0
    for f in masks:
        n = len(f); nret = n - shift_max
        if nret <= 0: continue
        f = np.array(f, dtype=float)
        for c in (0.5, f.mean()):
            tot = 0.0
            for kern, wgt in kernels_with_weights:
                lo = min(kern); vals = np.zeros(nret)
                for e, co in kern.items(): vals += co*f[e - lo: e - lo + nret]
                tot += wgt*float((vals**2).sum())
            rhs = cost*float(((f - c)**2).sum())
            worst = max(worst, tot/rhs if rhs > 0 else 0.0)
    print("   %-28s worst ratio %.4f" % (label, worst)); assert worst <= 1 + 1e-9
def masks_for(n):
    ms = [[(i % 2) for i in range(n)], [(i % 3 == 0)*1 for i in range(n)], [1 if i < n//2 else 0 for i in range(n)],
          [(i*i % 7 < 3)*1 for i in range(n)], [[0, 0, 1, 0, 1, 1][i % 6] for i in range(n)], [(i % 4 < 2)*1 for i in range(n)]]
    ms += [list(rng.integers(0, 2, n)) for _ in range(30)]
    return [m for m in ms if 0 < sum(m) < len(m)]
D = 6
pairs = [({u: 1, v: -1}, 1/(D*(D - 1))) for u in range(D) for v in range(D) if u != v]
for n in (D, D + 1, 2*D, 40): cell_test(pairs, D - 1, 2*D/(D - 1), masks_for(n), "pairs D=6, cell %d" % n)
D = 6; perms = list(itertools.permutations(range(D), 3))
v3 = [(vandermonde(us), 1/len(perms)) for us in perms]
for n in (3*(D - 1) + 1, 3*(D - 1) + 2, 40): cell_test(v3, 3*(D - 1), 6*D**3/(D*(D - 1)*(D - 2)), masks_for(n), "ordinary t=3 D=6, cell %d" % n)
D = 9; tri = {u: D - abs(u) for u in range(1 - D, D)}
s2 = []; pg = 0.0
for Us in itertools.product(range(1 - D, D), repeat=2):
    if 0 in Us or abs(Us[0]) == abs(Us[1]): continue
    wgt = tri[Us[0]]*tri[Us[1]]/D**4; pg += wgt; s2.append((signed_det(Us), wgt))
s2 = [(k, w_/pg) for k, w_ in s2]
span = max(max(k) - min(k) for k, _ in s2)
def cell_test_centered(kws, cost, masks, label):
    worst = 0.0
    for f in masks:
        n = len(f); f = np.array(f, dtype=float)
        lo_all = min(min(k) for k, _ in kws); hi_all = max(max(k) for k, _ in kws)
        nret = n - (hi_all - lo_all)
        if nret <= 0: continue
        tot = 0.0
        for kern, wgt in kws:
            vals = np.zeros(nret)
            for e, co in kern.items(): vals += co*f[e - lo_all: e - lo_all + nret]
            tot += wgt*float((vals**2).sum())
        rhs = cost*float(((f - 0.5)**2).sum())
        worst = max(worst, tot/rhs)
    print("   %-28s worst ratio %.4f" % (label, worst)); assert worst <= 1 + 1e-9
for n in (span + 1, span + 3, 90): cell_test_centered(s2, 8/(1 - 4/D), masks_for(n), "signed t=2 D=9, cell %d" % n)
