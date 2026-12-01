# Independent tests of the temporal-lift argument on real noncoprime rational cycles and on synthetic moduli.
import random, itertools, math
from math import gcd
from fractions import Fraction as Fr
import mpmath as mp
import numpy as np
mp.mp.dps = 60
random.seed(21)
def build(m, k, g, beta):
    """random primitive positive rational 3n+1 cycle with reduced slope k/m, g laps, binary lift, span <= 1+beta"""
    M = g*m
    rank = [(-j*k) % m for j in range(M)]
    dbase = [(k + rank[(j+1) % M] - rank[j])//m for j in range(M)]
    for _ in range(200):
        e = [0]*M
        for j in range(1, M):
            if rank[j] <= beta*m and random.random() < 0.45: e[j] = 1
        # legality: delta_{j+1} = d + e_{j+1} - e_j >= 1
        for j in range(M - 1, -1, -1):
            jn = (j + 1) % M
            if dbase[j] + e[jn] - e[j] < 1: e[j] = 0
        w = [dbase[j] + e[(j+1) % M] - e[j] for j in range(M)]
        if min(w) < 1 or sum(w) != g*k: continue
        if any(M % t == 0 and w == w[:t]*(M//t) for t in range(1, M)): continue
        if not any(e): continue
        return w, e, rank
    return None
def orbit(w):
    M = len(w); K = sum(w); D = 2**K - 3**M
    C = 0; Kj = 0
    for d in w: C = 3*C + (1 << Kj); Kj += d
    x = Fr(C, D); xs = [x]
    for d in w[:-1]: xs.append((3*xs[-1] + 1)/2**d)
    assert (3*xs[-1] + 1)/2**w[-1] == x and len(set(xs)) == M
    return xs
def multorder(u, n):
    if n == 1: return 1
    o = 1; v = u % n
    while v != 1: v = v*u % n; o += 1
    return o
stats = dict(cycles=0, shear=0, sheet=0, partial=0, model=0)
worst_model = mp.mpf(0); worst_lap = mp.mpf(0); worst_glob = mp.mpf(0); max_mult_ratio = 0.0
for trial in range(140):
    m, k = random.choice([(3, 5), (5, 8), (7, 12), (12, 19), (17, 27), (29, 46), (41, 65), (53, 84)])
    g = random.choice([2, 2, 3, 4, 6]); beta = random.choice([1/3, 0.5, 1.0])
    built = build(m, k, g, beta)
    if built is None: continue
    w, e, rank = built; M = g*m; K = g*k
    xs = orbit(w); b = xs[0].denominator
    assert all(x.denominator == b for x in xs)
    Y = [(1 << e[j])*xs[j].numerator for j in range(M)]
    u = pow(3, m, b)*pow(pow(2, k, b), -1, b) % b
    assert multorder(u, b) == g                                         # order theorem on these rows
    span = mp.mpf(max(rank[j] + m*e[j] for j in range(M)))/m
    Bstep = mp.mpf(2)**(-mp.mpf(k)/m)*(2**span - 1)
    z = [mp.mpf(2)**(mp.mpf(rank[j])/m)*Y[j]/b for j in range(M)]
    assert all(abs(z[(j+1) % M] - z[j]) <= Bstep*(1 + mp.mpf(10)**-40) for j in range(M))
    # centered lap around time 0: representatives j in [-floor(m/2), ceil(m/2))
    X = z[0]
    for jj in range(-(m//2), (m + 1)//2):
        j = jj % M; i = rank[j]
        dev = abs(mp.mpf(Y[j])/b - X*mp.mpf(2)**(-mp.mpf(i)/m))
        worst_lap = max(worst_lap, dev/(m*(2**span - 1)/6))
    worst_glob = max(worst_glob, max(abs(zz - X) for zz in z)/(mp.mpf(M)/2*Bstep))
    tau = (-pow(k, -1, m)) % m if m > 1 else 0
    assert (-k*tau) % m == 1 % m
    two_inv = pow(2, -1, b)
    for s in (0, 1, 2, 5, 11):
        T = tau + s*m
        v = pow(3, T, b)*pow(two_inv, (k*T + 1)//m, b) % b
        assert (k*T + 1) % m == 0 and pow(v, m, b) == pow(u, T, b)*two_inv % b
        for j in range(M):
            for hh in range(1, m - rank[j]):
                assert Y[(j + hh*T) % M] % b == pow(v, hh, b)*Y[j] % b
                stats['shear'] += 1
                if hh >= 6: break
        # stencils of order a at a random rank, all laps
        for a in (1, 2, 3):
            hs = [random.randint(1, 3) for _ in range(a)]
            if sum(hs) >= m - 1: continue
            P = {0: 1}
            for hh in hs:
                nP = {}
                for d0, c0 in P.items():
                    nP[d0 + hh] = nP.get(d0 + hh, 0) + c0; nP[d0] = nP.get(d0, 0) - c0
                P = {d0: c0 for d0, c0 in nP.items() if c0}
            i = random.randint(0, m - 1 - sum(hs))
            j0 = next(j for j in range(m) if rank[j] == i)
            Pv = sum(c0*pow(v, d0, b) for d0, c0 in P.items()) % b
            ds = gcd(Pv, b)
            res = []
            for l in range(g):
                val = sum(c0*Y[(j0 + l*m + d0*T) % M] for d0, c0 in P.items())
                assert val % b == Y[j0]*pow(u, l, b)*Pv % b
                res.append(val % b)
                # archimedean model at this lap: sum c y = t^i P(t) z_J + error, |error| <= Bstep*T*sum h|c_h|
                tt = mp.mpf(2)**(-mp.mpf(1)/m)
                model = tt**i*sum(c0*tt**d0 for d0, c0 in P.items())*z[(j0 + l*m) % M]
                err = abs(mp.mpf(val)/b - model)
                cap = Bstep*T*sum(d0*abs(c0) for d0, c0 in P.items())
                if cap > 0: worst_model = max(worst_model, err/cap)
                stats['model'] += 1
            distinct = len(set(res)); mult = max(res.count(r_) for r_ in set(res))
            od = multorder(u % (b//ds), b//ds) if b//ds > 1 else 1
            assert distinct == od and mult == g//od and mult <= ds
            stats['sheet'] += 1; stats['partial'] += (mult > 1)
            max_mult_ratio = max(max_mult_ratio, mult/ds)
    stats['cycles'] += 1
print("real noncoprime cycles built: %d (m up to 53, g up to 6); order theorem holds on each" % stats['cycles'])
print("   shear Y_{j+hT} = v^h Y_j (mod b): %d identities; stencil sheets: %d (lap partly lost in %d); multiplicity always g/ord_{b/d}(u) and <= d" % (stats['shear'], stats['sheet'], stats['partial']))
print("   centered-lap error / [m(2^Span-1)/6] <= %s; global |z-X| / [(M/2) step] <= %s; top-level model error / [step*T*sum h|c_h|] <= %s"
      % (mp.nstr(worst_lap, 4), mp.nstr(worst_glob, 4), mp.nstr(worst_model, 4)))
# ---- synthetic test of the two prime-power facts behind (8), and of (8) itself
def prime_powers(n):
    out = []; p = 3; nn = n
    while nn > 1:
        if nn % p == 0:
            j = 0
            while nn % p == 0: nn //= p; j += 1; out.append((p, j))
        p += 2
    return out
low = high = ineq = 0; worst8 = 0.0
for trial in range(400):
    b = 1
    for p in random.sample([5, 7, 11, 13, 17, 19, 23, 31, 73, 127, 257, 337, 683], random.randint(1, 4)): b *= p**random.randint(1, 3)
    m = random.choice([5, 7, 12, 17, 29]); k = random.choice([kk for kk in range(m + 1, 2*m) if gcd(kk, m) == 1])
    cc = random.choice([x for x in range(2, 60) if gcd(x, b) == 1])              # plays the role of 3
    two_inv = pow(2, -1, b)
    u = pow(cc, m, b)*pow(two_inv, k, b) % b
    tau = (-pow(k, -1, m)) % m
    H = 3; Bd = random.choice([2, 3, 5, 8]); R = random.choice([4, 9, 25])
    vs = []
    for s in range(R):
        T = tau + s*m
        vs.append(pow(cc, T, b)*pow(two_inv, (k*T + 1)//m, b) % b)
        assert pow(vs[-1], m, b) == pow(u, T, b)*two_inv % b and vs[-1] == vs[0]*pow(u, s, b) % b
    pps = prime_powers(b)
    for (p, j) in pps:
        pj = p**j; d = multorder(u % pj, pj)
        for hh in range(1, H + 1):
            hits = [s for s in range(R) if (pow(vs[s], hh, pj) - 1) % pj == 0]
            if d < Bd:
                for s in hits: assert (pow(2, hh*d, pj) - 1) % pj == 0
                low += len(hits)
            else:
                period = d//gcd(d, hh)
                assert len({s % period for s in hits}) <= 1 and len(hits) <= R/period + 1
                high += 1
    # inequality (8) for random stencils of order a
    a = random.randint(1, 3); hs = [random.randint(1, H) for _ in range(a)]
    Qlog = sum(math.log2(2**(hh*d) - 1) for hh in range(1, H + 1) for d in range(1, Bd))
    lhs = 0.0
    for s in range(R):
        val = 1
        for hh in hs: val = val*(pow(vs[s], hh, b) - 1) % b
        lhs += math.log2(gcd(val, b)) if val else math.log2(b)
    lhs /= R
    rhs = a*Qlog + a*(H/Bd + 1/R)*math.log2(b)
    assert lhs <= rhs + 1e-9; ineq += 1; worst8 = max(worst8, lhs/rhs if rhs else 0)
print("synthetic moduli: low-order prime powers dividing v^h - 1 always divide 2^(hd) - 1 (%d hits); high-order hits confined to one class (%d cases); inequality (8) holds in %d cases (largest lhs/rhs %.3f)" % (low, high, ineq, worst8))
# ---- Parseval on Z/M with an arbitrary time step T (unit or not): sum over all centers of E|P f|^2 <= cost * |f|^2
rng = np.random.default_rng(4); worstP = 0.0; cases = 0
for M_ in (12, 30, 35, 64):
    for T in (1, 5, 7, 6, 10, M_ - 1):
        for D_ in (3, 5):
            f = rng.integers(0, 2, M_) - 0.5
            mask = rng.integers(0, 2, M_)
            f = f*mask                                                  # zero outside an arbitrary "cell" set
            tot = 0.0; n = 0
            for a_, b_ in itertools.permutations(range(D_), 2):          # conditioned pairs: z^a - z^b
                vals = np.array([f[(J + a_*T) % M_] - f[(J + b_*T) % M_] for J in range(M_)])
                tot += float((vals**2).sum()); n += 1
            ratio = (tot/n)/((2*D_/(D_ - 1))*float((f**2).sum()))
            worstP = max(worstP, ratio); cases += 1
            # second level: product of two independent pairs
            tot = 0.0; n = 0
            for a_, b_ in itertools.permutations(range(D_), 2):
                for c_, d_ in itertools.permutations(range(D_), 2):
                    vals = np.array([f[(J + (a_ + c_)*T) % M_] - f[(J + (a_ + d_)*T) % M_] - f[(J + (b_ + c_)*T) % M_] + f[(J + (b_ + d_)*T) % M_] for J in range(M_)])
                    tot += float((vals**2).sum()); n += 1
            ratio = (tot/n)/((2*D_/(D_ - 1))**2*float((f**2).sum()))
            worstP = max(worstP, ratio); cases += 1
print("Parseval on Z/M with time steps including non-units: %d cases, energy / (cost * norm) <= %.4f" % (cases, worstP))
