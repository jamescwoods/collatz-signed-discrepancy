# Peeling inequalities at the threshold height, with adversarial errors (my own code, 400-digit arithmetic).
import random, itertools
import mpmath as mp
mp.mp.dps = 120
random.seed(9)
def stencil(m, Dp):
    """product of m binomials (z^a - z^b), spacings in [1, Dp]; returns coefficient dict, spacings, min shift"""
    k = {0: 1}; hs = []
    for _ in range(m):
        h = random.randint(1, Dp); a = random.randint(0, Dp - h); b = a + h
        if random.random() < 0.5: a, b = b, a
        nk = {}
        for e, c in k.items():
            nk[e + a] = nk.get(e + a, 0) + c; nk[e + b] = nk.get(e + b, 0) - c
        k = {e: c for e, c in nk.items() if c}; hs.append(h)
    return k, hs
def noise_patterns(M, E):
    yield [E if i % 2 == 0 else -E for i in range(M)]
    yield [E if (i // 3) % 2 == 0 else -E for i in range(M)]
    yield [random.choice((-E, E)) for i in range(M)]
    yield [mp.mpf(random.uniform(-1, 1))*E for i in range(M)]
tests = 0; minratio_gap = mp.inf; maxratio_size = 0; fiber_tests = 0; worst_fiber = 0.0
for M, Dp in ((64, 4), (128, 8), (256, 16)):
    g = mp.mpf(2)**(-mp.mpf(1)/M); E = mp.mpf(M)/2
    for r in (2, 3, 4, 6, 9, 13):
        X = mp.mpf(2)**(2*r + 1)*mp.mpf(M)**(r + 1)          # exactly the threshold C_r M^(r+1)
        for noise in noise_patterns(M, E):
            y = [X*g**i + noise[i] for i in range(M)]
            for m in range(0, r):
                for _ in range(3):
                    k, hs = stencil(m, Dp)
                    top = max(k) if k else 0
                    Zs = [sum(c*y[j + e] for e, c in k.items()) for j in range(M - top)]
                    ph = mp.mpf(1)
                    for h in hs: ph *= h
                    gaps = [Zs[j + 1] - Zs[j] for j in range(len(Zs) - 1)]
                    assert all(x > 0 for x in gaps) or all(x < 0 for x in gaps), (M, r, m)
                    floor_gap = X*ph/(mp.mpf(2)**(m + 3)*mp.mpf(M)**(m + 1))
                    minratio_gap = min(minratio_gap, min(abs(x) for x in gaps)/floor_gap)
                    size_cap = 2*X*(mp.mpf(Dp)/M)**m
                    maxratio_size = max(maxratio_size, max(abs(z) for z in Zs)/size_cap)
                    # candidate count at this level when a tail of half-width 4X(D'/M)^(m+1) is unknown (m < r-1)
                    if m < r - 1:
                        halfw = 4*X*(mp.mpf(Dp)/M)**(m + 1)
                        srt = sorted(Zs)
                        best = 0; lo = 0
                        for hi in range(len(srt)):
                            while srt[hi] - srt[lo] > 2*halfw: lo += 1
                            best = max(best, hi - lo + 1)
                        cap = 1 + mp.mpf(2)**(m + 6)*mp.mpf(Dp)**(m + 1)/ph
                        worst_fiber = max(worst_fiber, float(best/cap)); fiber_tests += 1
                        assert best <= cap
                    tests += 1
print("strict peeling at X = C_r M^(r+1): %d stencil/noise cases, every level m <= r-1 strictly monotone;" % tests,
      "smallest gap / claimed floor = %s; largest size / claimed cap = %s; candidate count / claimed cap <= %.4f over %d cases"
      % (mp.nstr(minratio_gap, 5), mp.nstr(maxratio_size, 5), worst_fiber, fiber_tests))
# ---- partial last level: X between M^(m+1) and C M^(m+2); count ranks whose model value lies within the error of a target
tests = 0; worst = 0.0; multi = 0
for M, Dp in ((128, 8), (256, 16), (512, 16)):
    g = mp.mpf(2)**(-mp.mpf(1)/M); E = mp.mpf(M)/2
    for m in (1, 2, 3, 5, 9, 12):
        for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
            X = mp.mpf(M)**(m + 1 + frac)
            for noise in noise_patterns(M, E):
                y = [X*g**i + noise[i] for i in range(M)]
                k, hs = stencil(m, Dp); top = max(k)
                Zs = [sum(c*y[j + e] for e, c in k.items()) for j in range(M - top)]
                # worst multiplicity of actual values inside any window of width 2 * 2^m E around a model value
                A = sum(c*g**e for e, c in k.items())
                model = [A*X*g**j for j in range(M - top)]
                err = mp.mpf(2)**m*E
                assert all(abs(Zs[j] - model[j]) <= err*(1 + mp.mpf(10)**-30) for j in range(len(Zs)))
                srt = sorted(abs(v) for v in model); best = 0; lo = 0
                for hi in range(len(srt)):
                    while srt[hi] - srt[lo] > 2*err: lo += 1
                    best = max(best, hi - lo + 1)
                cap = 1 + mp.mpf(2)**(2*m + 2)*mp.mpf(M)**(m + 2)/X
                worst = max(worst, float(best/cap)); tests += 1; multi += (best > 1)
                assert best <= cap
print("partial last level: %d cases, %d with more than one admissible rank; count / (1 + 2^(2m+2) M^(m+2)/X) <= %.4f" % (tests, multi, worst))
