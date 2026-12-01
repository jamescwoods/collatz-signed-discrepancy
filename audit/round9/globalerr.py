# Global (full-period) error of the mixed cubic on real rational cycles: actual six-tap sum versus z_J f^i P(f^(hU), f^V).
import random, math, io, contextlib
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 60
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import returns as Rt          # my own builder / lattice helpers (its self-test output is suppressed)
random.seed(99)
worst = 0.0; n = 0; worstX = 0.0
for trial in range(300):
    m, k = random.choice([(41, 65), (53, 84), (65, 103), (94, 149), (147, 233)])
    g = random.choice([2, 3, 4]); beta = random.choice([1/3, 0.4274])
    built = Rt.build(m, k, g, beta)
    if built is None: continue
    w, e, rank, dbase = built; M = g*m
    xs = Rt.orbit(w); b = xs[0].denominator
    Y = [(1 << e[j])*xs[j].numerator for j in range(M)]
    f = mp.mpf(2)**(-mp.mpf(1)/m)
    z = [mp.mpf(2)**(mp.mpf(rank[j])/m)*Y[j]/b for j in range(M)]
    span = mp.mpf(max(rank[j] + m*e[j] for j in range(M)))/m
    step = mp.mpf(2)**(-mp.mpf(k)/m)*(2**span - 1)
    sh = max(1, round(m**0.25)); sT = max(1, round(m**0.75))
    e1, e2 = Rt.reduce_basis(m, k, sh, sT)
    tau = (-pow(k, -1, m)) % m
    X = max(z)
    for rep in range(30):
        i_, j_ = random.randrange(0, 3), random.randrange(0, 3)
        E = (i_*e1[0] + j_*e2[0], i_*e1[1] + j_*e2[1])
        if E[0] == 0: continue
        h, T = E; T0 = tau + random.randrange(0, 3)*m
        U = random.choice([-2, -1, 1, 2]); V = random.choice([-2, -1, 1, 2])
        if h*U == V: continue
        x, y = f**(h*U), f**V
        Pm = (x-1)*(y-1)*(x-y)
        # four translates of the first difference (x-1): monomials of (y-1)(x-y) = xy - y^2 - x + y
        four = [((1, 1), 1), ((0, 2), -1), ((1, 0), -1), ((0, 1), 1)]
        for J in random.sample(range(M), min(M, 30)):
            ok = True; tot = mp.mpf(0); bound = mp.mpf(0)
            for (a, c), s in four:
                r0 = rank[J] + a*U*h + c*V; t0 = a*U*T + c*V*T0
                r1 = r0 + U*h; t1 = t0 + U*T
                if not (0 <= r0 < m and 0 <= r1 < m): ok = False; break
                assert rank[(J+t0) % M] == r0 and rank[(J+t1) % M] == r1
                tot += s*(mp.mpf(Y[(J+t1) % M]) - Y[(J+t0) % M])/b
                # each first difference: f^r0 [ f^(hU)(z_{J'+UT}-z_{J'}) + (f^(hU)-1)(z_{J'}-z_J) ] + model at z_J
                dist = min(abs(t0) % M, M - abs(t0) % M)
                bound += f**r0*(f**(h*U)*step*abs(U*T) + abs(f**(h*U)-1)*step*dist)
            if not ok: continue
            model = z[J]*f**rank[J]*Pm
            err = abs(tot - model)
            worst = max(worst, float(err/bound)); n += 1
            # second replacement z_J -> X costs |z_J - X| |P| f^i <= step*(M/2)*|P|
            worstX = max(worstX, float(abs(z[J]-X)*abs(Pm)/(step*M*abs(Pm)))) if Pm != 0 else worstX
print("global mixed-cubic checks: %d ; worst |actual - z_J f^i P| / predicted bound = %.3f (<= 1) ; max |z_J - X|/(step*M) = %.3f" % (n, worst, worstX))
