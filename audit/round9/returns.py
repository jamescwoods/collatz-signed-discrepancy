# Independent tests of the rank/time lattice claims on real primitive rational 3n+1 cycles (my own builder), and of
# the short-return error bounds on the actual normalised heights.
import random, math
from math import gcd
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50
random.seed(5)
def build(m, k, g, beta):
    M = g*m
    rank = [(-j*k) % m for j in range(M)]
    dbase = [(k + rank[(j+1) % M] - rank[j])//m for j in range(M)]
    for _ in range(300):
        e = [0]*M
        for j in range(1, M):
            if rank[j] <= beta*m and random.random() < 0.45: e[j] = 1
        for j in range(M-1, -1, -1):
            jn = (j+1) % M
            if dbase[j] + e[jn] - e[j] < 1: e[j] = 0
        w = [dbase[j] + e[(j+1) % M] - e[j] for j in range(M)]
        if min(w) < 1 or sum(w) != g*k: continue
        if any(M % t == 0 and w == w[:t]*(M//t) for t in range(1, M)): continue
        if not any(e): continue
        return w, e, rank, dbase
    return None
def orbit(w):
    M = len(w); K = sum(w); Dn = 2**K - 3**M
    C = 0; Kj = 0
    for d in w: C = 3*C + (1 << Kj); Kj += d
    x = Fr(C, Dn); xs = [x]
    for d in w[:-1]: xs.append((3*xs[-1] + 1)/2**d)
    assert (3*xs[-1] + 1)/2**w[-1] == x and len(set(xs)) == M
    return xs
def multorder(u, n):
    if n == 1: return 1
    o = 1; v = u % n
    while v != 1: v = v*u % n; o += 1
    return o
def reduce_basis(m, k, sh, sT):
    # Lagrange-Gauss on the lattice {(h,T): h + kT = 0 mod m} with norm (h/sh)^2 + (T/sT)^2 (exact rationals)
    def nrm(v): return Fr(v[0]*v[0], sh*sh) + Fr(v[1]*v[1], sT*sT)
    def dot(u, v): return Fr(u[0]*v[0], sh*sh) + Fr(u[1]*v[1], sT*sT)
    a, b = (m, 0), ((-k) % m, 1)
    while True:
        if nrm(a) > nrm(b): a, b = b, a
        mu = dot(a, b)/nrm(a); q = math.floor(mu + Fr(1, 2))
        if q == 0: break
        b = (b[0]-q*a[0], b[1]-q*a[1])
    return a, b
def vunit(m, k, b, E):
    h, T = E
    assert (k*T + h) % m == 0
    return pow(3, T, b)*pow(2, -((k*T + h)//m), b) % b
stats = dict(cycles=0, shift=0, det=0, cubic=0, laps=0, hermite=0)
maxratio = 0.0; worst_first = 0.0
for trial in range(400):
    m, k = random.choice([(12, 19), (17, 27), (29, 46), (41, 65), (53, 84), (65, 103), (94, 149)])
    g = random.choice([2, 3, 4, 5, 6]); beta = random.choice([1/3, 0.4274, 0.5])
    built = build(m, k, g, beta)
    if built is None: continue
    w, e, rank, dbase = built; M = g*m
    xs = orbit(w); b = xs[0].denominator
    if b == 1: continue
    Y = [(1 << e[j])*xs[j].numerator for j in range(M)]
    assert all(gcd(y, b) == 1 for y in Y) and b % 2 == 1 and b % 3 != 0
    u = pow(3, m, b)*pow(2, -k, b) % b
    assert multorder(u, b) == g
    stats['cycles'] += 1
    # shift identity for arbitrary lattice vectors: Y_{J+T} = v(E) Y_J whenever rank(J)+h stays in [0,m)
    sh = max(1, round(m**0.25)); sT = max(1, round(m**0.75))
    e1, e2 = reduce_basis(m, k, sh, sT)
    det = e1[0]*e2[1] - e1[1]*e2[0]
    assert abs(det) == m
    # Hermite bound and second-vector bound in normalised coordinates (covolume m/(sh*sT))
    cov = Fr(m, sh*sT)
    l1 = Fr(e1[0]**2, sh*sh) + Fr(e1[1]**2, sT*sT); l2 = Fr(e2[0]**2, sh*sh) + Fr(e2[1]**2, sT*sT)
    assert 3*l1*l1 <= 4*cov*cov and l1*l2*3 <= 4*cov*cov + 0*l1 or l1*l2 <= cov*cov*Fr(4, 3)
    stats['hermite'] += 1
    v1, v2 = vunit(m, k, b, e1), vunit(m, k, b, e2)
    sgn = det//m
    assert pow(v1, e2[1], b)*pow(v2, -e1[1], b) % b == pow(2, -sgn, b)
    stats['det'] += 1
    for E in (e1, e2, (e1[0]+e2[0], e1[1]+e2[1]), (2*e1[0]-e2[0], 2*e1[1]-e2[1])):
        h, T = E; vE = vunit(m, k, b, E)
        for J in range(M):
            if 0 <= rank[J] + h < m:
                assert rank[(J+T) % M] == rank[J] + h
                assert Y[(J+T) % M] % b == vE*Y[J] % b
                stats['shift'] += 1
    # mixed cubic residues and lap multiplicity
    tau = (-pow(k, -1, m)) % m
    for rep in range(12):
        i_, j_ = random.randrange(0, 4), random.randrange(0, 4)
        E = (i_*e1[0] + j_*e2[0], i_*e1[1] + j_*e2[1])
        if E[0] == 0: continue
        T0 = tau + random.randrange(0, 4)*m
        U = random.choice([-2, -1, 1, 2]); V = random.choice([-2, -1, 1, 2])
        if E[0]*U == V: continue
        x = pow(vunit(m, k, b, E), U, b); y = pow(vunit(m, k, b, (1, T0)), V, b)
        Pmod = (x-1)*(y-1)*(x-y) % b
        mono = {(2, 1): 1, (1, 2): -1, (2, 0): -1, (0, 2): 1, (1, 0): 1, (0, 1): -1}
        for J in random.sample(range(M), min(M, 40)):
            taps = [(a*U*E[1] + c*V*T0, rank[J] + a*U*E[0] + c*V, s) for (a, c), s in mono.items()]
            if min(r for _, r, _ in taps) < 0 or max(r for _, r, _ in taps) >= m: continue
            for t, r, s in taps: assert rank[(J+t) % M] == r
            tot = sum(s*Y[(J+t) % M] for t, r, s in taps)
            assert (tot - Y[J]*Pmod) % b == 0
            stats['cubic'] += 1
            # laps consistent with the observed residue
            dP = gcd(Pmod, b)
            lapsok = sum(1 for l in range(g) if (pow(u, l, b)*Pmod - Pmod) % b == 0)
            assert lapsok == g//multorder(u, b//dP) and lapsok <= dP
            maxratio = max(maxratio, lapsok/dP); stats['laps'] += 1
    # archimedean: first differences along a short return on the centred lap
    f = mp.mpf(2)**(-mp.mpf(1)/m)
    z = [mp.mpf(2)**(mp.mpf(rank[j])/m)*Y[j]/b for j in range(M)]
    span = mp.mpf(max(rank[j] + m*e[j] for j in range(M)))/m
    step = mp.mpf(2)**(-mp.mpf(k)/m)*(2**span - 1)
    X = z[0]
    h, T = e1 if e1[0] > 0 else (-e1[0], -e1[1])
    for jj in range(-(m//2), (m+1)//2):
        for Uu in (1, 2, 3):
            j2 = jj + Uu*T
            if not (-(m//2) <= j2 < (m+1)//2): continue
            i = rank[jj % M]
            if not (0 <= i + Uu*h < m): continue
            actual = (mp.mpf(Y[j2 % M]) - Y[jj % M])/b
            model = f**i*(f**(Uu*h) - 1)*X
            # predicted: |error| <= step*|U T| + |f^(hU)-1| * |z_j - X|,  |z_j - X| <= (m/2) step on the centred lap
            bound = step*abs(Uu*T) + abs(f**(Uu*h) - 1)*(mp.mpf(m)/2)*step
            worst_first = max(worst_first, float(abs(actual - model)/bound))
print(stats)
print("max laps/gcd(b,P) = %.3f (<= 1) ; worst first-difference error / predicted bound = %.3f (<= 1)" % (maxratio, worst_first))
