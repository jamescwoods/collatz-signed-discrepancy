#!/usr/bin/env python3
"""
collatz_round19_tests.py -- falsification / reach tests for the round-19 moonshot memo.

  A. Block-telescoping ("corner") identity, exact rational arithmetic, q in {3,5};
     bi-adic clamp lemmas checked on every known cycle of signed 3x+1 (3x-1 = negatives)
     and of 5x+1, and on rational cycles (Gate 2).
  A3/A4. Theorem A (piece bound) on random rational cycles; corollary with Hercher + effective Baker.
  B. Clamp reach on 2-piece periodic templates v^n u^m (unbounded span AND unbounded runs).
  C. Census of every rotation class with gcd(K,M)=1, M < K <= 2M, K <= KMAX (q = 3, both
     signs of D = 2^K - 3^M): (R1) repulsion test -- small reduced denominators b vs the
     uniform-residue null; (R2) shape selection -- span/runs percentiles of small-b classes;
     (R3) flat-word anti-divisibility.
  D. Heuristic expected number of integer cycle classes, split by sign of D.

Conventions: valuation word w = (a_0..a_{M-1}), K = sum a, d_k = a_0+..+a_{k-1},
C(w) = sum_k q^{M-1-k} 2^{d_k}, D = 2^K - q^M, rational cycle point x(w) = C/D,
height H_k = M d_k - K k (gcd(K,M)=1), Span = max H / M after rotating so min H = 0.

Usage: python3 collatz_round19_tests.py [KMAX=30] [NTEMPLATE=60]   (~15 s, ~1 GB RAM)
"""
import sys, math, random, time
from fractions import Fraction
from math import gcd, comb
import numpy as np
from sympy import factorint, divisors, totient

LN2, LN3 = math.log(2), math.log(3)


# ---------------------------------------------------------------- basics
def C_of(w, q=3):
    M, d, C = len(w), 0, 0
    for k, a in enumerate(w):
        C += q ** (M - 1 - k) << d
        d += a
    return C


def KM(w):
    return sum(w), len(w)


def xstar(w, q=3):
    K, M = KM(w)
    return Fraction(C_of(w, q), 2 ** K - q ** M)


def corner_x(blocks, q=3):
    """x(B_1..B_r) = x*(B_r) + D^-1 * sum_i (x*(B_{i-1}) - x*(B_i)) 2^{K_<i} q^{M_>=i}."""
    K = sum(map(sum, blocks)); M = sum(map(len, blocks)); D = 2 ** K - q ** M
    y = [xstar(B, q) for B in blocks]
    tot, Kpre, Msuf = Fraction(0), 0, M
    for i, B in enumerate(blocks):
        tot += (y[i - 1] - y[i]) * (2 ** Kpre * q ** Msuf)
        Kpre += sum(B); Msuf -= len(B)
    return y[-1] + tot / D


def v2(n):
    n = abs(n)
    return (n & -n).bit_length() - 1


def cycle_word(x0, q=3, maxlen=100000):
    x, xs, w = Fraction(x0), [], []
    for _ in range(maxlen):
        xs.append(x)
        y = q * x + 1
        a = v2(y.numerator)
        x = y / 2 ** a
        w.append(a)
        if x == xs[0]:
            return xs, w
    raise ValueError("no cycle")


def H_profile(w):
    K, M = KM(w); d, H = 0, []
    for k, a in enumerate(w):
        H.append(M * d - K * k); d += a
    return H


# ---------------------------------------------------------------- A
def expA(seed=1):
    rng = random.Random(seed)
    trials = mism = 0
    for q in (3, 5):
        for _ in range(3000):
            L = rng.randint(2, 30)
            w = [rng.choice([1, 1, 1, 2, 2, 3, 4, 5]) for _ in range(L)]
            K, M = KM(w)
            r = rng.randint(1, min(L, 8))
            cuts = sorted(rng.sample(range(1, L), r - 1)) if r > 1 else []
            blocks, prev = [], 0
            for c in cuts + [L]:
                blocks.append(w[prev:c]); prev = c
            trials += 1
            if corner_x(blocks, q) != xstar(w, q):
                mism += 1
    print(f"[A1] corner identity: {trials} random words/decompositions (q=3,5): mismatches = {mism}")

    def clamp(x0, q):
        xs, w = cycle_word(x0, q); M = len(w); good = bad = 0
        for s in range(M):
            y = xs[s]
            for j in range(1, M):
                past = [w[(s - j + i) % M] for i in range(j)]   # block ending at y
                fut = [w[(s + i) % M] for i in range(j)]        # block starting at y
                for B, kind in ((past, 3), (fut, 2)):
                    xb = xstar(B, q)
                    N = xb.denominator * y.numerator - xb.numerator * y.denominator
                    mod = q ** len(B) if kind == 3 else 2 ** (sum(B) + 1)
                    if N != 0 and N % mod == 0:
                        good += 1
                    else:
                        bad += 1
        return w, good, bad

    tests = [(1, 3), (-1, 3), (-5, 3), (-17, 3), (1, 5), (13, 5), (17, 5),
             (Fraction(19, 5), 3), (Fraction(23, 5), 3), (xstar([1, 2, 1, 1, 3, 2, 1, 3]), 3)]
    for x0, q in tests:
        w, good, bad = clamp(x0, q)
        print(f"[A2] q={q} cycle through {str(x0):>18}: word {w if len(w) < 9 else str(w[:8])+'...'} "
              f"clamp checks ok={good} fail={bad}")


# ---------------------------------------------------------------- B
def expB(N):
    pairs = [((1,), (2,)), ((1, 2), (1, 2, 2)), ((1, 1, 2), (2,)), ((1,), (1, 2, 2)),
             ((1, 2), (3,)), ((1,), (1, 3)), ((1, 1, 2), (1, 2, 1, 2, 2))]
    print(f"[B] 2-piece templates v^n u^m, 1 <= n,m <= {N}")
    print("    v        u            inst  integer  lemma_fail  clamp_excl  |Δ|<.05(excl)  max_span  max_runs")
    for v, u in pairs:
        xv, xu = xstar(v), xstar(u)
        cv, bv, cu, bu = xv.numerator, xv.denominator, xu.numerator, xu.denominator
        Kv, Mv = KM(v); Ku, Mu = KM(u)
        inst = integ = lf = excl = near = near_ex = maxruns = 0; maxspan = 0.0
        for n in range(1, N + 1):
            for m in range(1, N + 1):
                w = list(v) * n + list(u) * m
                K, M = Kv * n + Ku * m, Mv * n + Mu * m
                D = 2 ** K - 3 ** M
                C = C_of(w)
                inst += 1
                if C % D == 0:
                    integ += 1
                g = gcd(C, abs(D)); c1, b1 = C // g, D // g
                if b1 < 0:
                    c1, b1 = -c1, -b1
                N2 = bv * c1 - cv * b1; N3 = bu * c1 - cu * b1
                if N2 == 0 or N3 == 0 or N2 % 2 ** (Kv * n + 1) or N3 % 3 ** (Mu * m):
                    lf += 1
                # Archimedean bound for a hypothetical INTEGER cycle with this word
                Delta = math.log1p(D / 3 ** M)                  # = K ln2 - M ln3
                Xmin = 1.0 / (3.0 * abs(math.expm1(Delta / M)))  # x_min <= this
                H = H_profile(w); Hmax, Hmin = max(H), min(H)
                X0 = Xmin * 2.0 ** (Hmax / M + abs(Delta) / LN2)  # bound on |x| at start of v^n
                ex = (Kv * n + 1 > math.log2(bv * X0 + abs(cv))) or \
                     (Mu * m * math.log2(3) > math.log2(bu * X0 + abs(cu)))
                excl += ex
                if abs(Delta) < 0.05:
                    near += 1; near_ex += ex
                maxspan = max(maxspan, (Hmax - Hmin) / M)
                maxruns = max(maxruns, sum(1 for a in w if a >= 2))
        print(f"    {str(v):8} {str(u):12} {inst:5}  {integ:6}  {lf:9}  {excl:10}  {near:5}({near_ex:5})  "
              f"{maxspan:8.1f}  {maxruns:8}")


# ---------------------------------------------------------------- C
def census_KM(K, M):
    """All rotation classes at (K,M), gcd=1, one canonical rep each (H_k > 0 for 1<=k<M)."""
    d = np.zeros(1, np.int64); C = np.zeros(1, np.int64)
    Hmax = np.zeros(1, np.int64); runs = np.zeros(1, np.int64); dfc = np.zeros(1, np.int64)
    for k in range(M):
        C = C + np.int64(3 ** (M - 1 - k)) * np.left_shift(np.int64(1), d)
        if k == M - 1:
            runs = runs + ((K - d) >= 2)
            break
        amax = (K - (M - k - 1)) - d
        parts = []
        for a in range(1, int(amax.max()) + 1):
            nd = d + a
            Hn = M * nd - K * (k + 1)
            mask = (a <= amax) & (Hn > 0)
            if mask.any():
                parts.append((nd[mask], C[mask], np.maximum(Hmax[mask], Hn[mask]),
                              runs[mask] + (1 if a >= 2 else 0), dfc[mask] + (Hn[mask] >= M)))
        d = np.concatenate([p[0] for p in parts]); C = np.concatenate([p[1] for p in parts])
        Hmax = np.concatenate([p[2] for p in parts]); runs = np.concatenate([p[3] for p in parts])
        dfc = np.concatenate([p[4] for p in parts])
    return C, Hmax, runs, dfc


def midrank(sorted_arr, vals):
    lo = np.searchsorted(sorted_arr, vals, 'left'); hi = np.searchsorted(sorted_arr, vals, 'right')
    return (lo + hi) / 2.0 / len(sorted_arr)


def expC(KMAX, Bsel=1000):
    Bs = [1, 10, 100, 1000, 10 ** 4, 10 ** 5]
    obs = {s: np.zeros(len(Bs)) for s in (1, -1)}
    exp_ = {s: np.zeros(len(Bs)) for s in (1, -1)}
    integer_found = []
    span_pct, runs_pct = [], []
    flat_tot = flat_unit = all_tot = all_unit = 0; null_unit = 0.0
    flat_small = 0; small_tot = 0; flat_frac_all = 0; flat_small_exp = 0.0
    few_tot = few_unit = 0; few_null = 0.0
    ncls = 0; t0 = time.time()
    for K in range(2, KMAX + 1):
        for M in range((K + 1) // 2, K):
            if gcd(K, M) != 1:
                continue
            D = 2 ** K - 3 ** M; s = 1 if D > 0 else -1; aD = abs(D)
            C, Hmax, runs, dfc = census_KM(K, M)
            n = len(C); ncls += n
            assert n == comb(K, M) // K, (K, M, n)
            g = np.gcd(C, np.int64(aD)); b = aD // g
            # R1
            divs = divisors(aD)
            for i, B in enumerate(Bs):
                obs[s][i] += np.count_nonzero(b <= B)
                exp_[s][i] += n * sum(int(totient(dv)) for dv in divs if dv <= B) / aD
            for x in C[b == 1]:
                integer_found.append((K, M, Fraction(int(x), D)))
            # R2: percentiles of small-b classes within their (K,M) population
            sm = b <= Bsel
            if sm.any() and n >= 20:
                span_pct.extend(midrank(np.sort(Hmax), Hmax[sm]))
                runs_pct.extend(midrank(np.sort(runs), runs[sm]))
            # R3: flat classes (Span <= 1.5) and gcd(C, D) == 1
            flat = Hmax <= 1.5 * M
            flat_tot += flat.sum(); flat_unit += (flat & (g == 1)).sum()
            all_tot += n; all_unit += (g == 1).sum()
            null_unit += n * int(totient(aD)) / aD
            small_tot += sm.sum(); flat_small += (sm & flat).sum(); flat_frac_all += flat.sum()
            flat_small_exp += sm.sum() * flat.mean()
            few = dfc <= 1          # at most one 'defect' (H_k >= M): few-term size-order relation
            few_tot += few.sum(); few_unit += (few & (g == 1)).sum(); few_null += few.sum() * int(totient(aD)) / aD
    print(f"[C] census q=3, K<={KMAX}: {ncls:,} rotation classes ({time.time()-t0:.0f}s)")
    print("    R1 repulsion: #classes with reduced denominator b <= B  (observed / uniform-residue null)")
    for s, lab in ((1, "D>0 (3x+1 side)"), (-1, "D<0 (3x-1 side)")):
        cells = "  ".join(f"B={B:<6}: {int(obs[s][i]):>6}/{exp_[s][i]:9.1f}" for i, B in enumerate(Bs))
        print(f"    {lab}: {cells}")
    print(f"    integer classes (b=1): {[(K, M, str(x)) for K, M, x in integer_found]}")
    sp, rp = np.array(span_pct), np.array(runs_pct)
    print(f"    R2 selection (classes with b <= {Bsel}, n={len(sp)}): mean span percentile = {sp.mean():.3f}"
          f" ± {sp.std()/max(1,np.sqrt(len(sp))):.3f}  (null 0.5);  mean runs percentile = {rp.mean():.3f}")
    print(f"       flat (Span<=1.5) classes among small-b: observed {flat_small} vs null {flat_small_exp:.1f}"
          f" (same-(K,M) baseline)")
    print(f"    R3 gcd(C,|D|)=1 rate: flat classes {flat_unit/max(1,flat_tot):.4f} (n={flat_tot}),"
          f" all classes {all_unit/all_tot:.4f}, uniform-null {null_unit/all_tot:.4f};"
          f" <=1 defect: {few_unit/max(1,few_tot):.4f} vs null {few_null/max(1,few_tot):.4f} (n={few_tot})")


# ---------------------------------------------------------------- D
def expD(KM_MAX=400):
    tot = {1: 0.0, -1: 0.0}; late = {1: 0.0, -1: 0.0}; top = []
    for K in range(2, KM_MAX + 1):
        for M in range((K + 1) // 2, K):
            if gcd(K, M) != 1:
                continue
            D = 2 ** K - 3 ** M
            if abs(D) == 1:
                continue
            e = math.exp(math.lgamma(K + 1) - math.lgamma(M + 1) - math.lgamma(K - M + 1)
                         - math.log(K) - math.log(abs(D)))
            s = 1 if D > 0 else -1
            tot[s] += e
            if K >= 12:
                late[s] += e
            top.append((e, K, M, s))
    top.sort(reverse=True)
    print(f"[D] heuristic E[# integer cycle classes], gcd(K,M)=1, |D|>1, K<={KM_MAX}:"
          f" D>0 total {tot[1]:.2f} (K>=12: {late[1]:.3f});  D<0 total {tot[-1]:.2f} (K>=12: {late[-1]:.3f})")
    print("    largest single (K,M) terms: " +
          ", ".join(f"({K},{M},{'+' if s > 0 else '-'}) {e:.2f}" for e, K, M, s in top[:8]))




# ---------------------------------------------------------------- A3 + corollary
def greedy_pieces(w, P=4):
    """Factor a word into consecutive pieces v^n (v primitive, |v| <= P), greedily longest."""
    i, pieces, L = 0, [], len(w)
    while i < L:
        best = (1, (w[i],), 1)
        for p in range(1, P + 1):
            if i + p > L:
                break
            v = tuple(w[i:i + p])
            if any(p % t == 0 and v == v[:t] * (p // t) for t in range(1, p)):
                continue                                     # not primitive
            n = 1
            while i + (n + 1) * p <= L and tuple(w[i + n * p:i + (n + 1) * p]) == v:
                n += 1
            if n * p > best[0]:
                best = (n * p, v, n)
        pieces.append((best[1], best[2])); i += best[0]
    return pieces


def expA3(trials=3000, seed=7):
    """Check Theorem A, M < 1.71 phi^r [log2(|x_min|+1+chi) + log2(2*beta*b')], on random rational cycles."""
    rng = random.Random(seed); phi = math.log2(3); worst = 0.0; viol = 0
    for _ in range(trials):
        w = [rng.choice([1, 1, 1, 2, 2, 3, 4]) for _ in range(rng.randint(4, 40))]
        if 2 ** sum(w) == 3 ** len(w):
            continue
        x = xstar(w); xs = []
        for a in w:
            xs.append(x); x = (3 * x + 1) / 2 ** a
        s = min(range(len(w)), key=lambda k: abs(xs[k]))
        wr = w[s:] + w[:s]; xm = abs(xs[s]); bprime = xs[s].denominator
        pcs = greedy_pieces(wr)
        beta = max(xstar(list(v)).denominator for v, n in pcs)
        chi = max(abs(xstar(list(v))) for v, n in pcs)
        bound = 1.71 * phi ** len(pcs) * (math.log2(float(xm) + 1 + float(chi)) + math.log2(2 * beta * bprime))
        worst = max(worst, len(w) / bound); viol += len(w) >= bound
    print(f"[A3] Theorem A on {trials} random rational cycles (incl. b' factor): violations = {viol},"
          f" max M/bound = {worst:.3f}")


def corollary(Mmin=72_057_431_991, logbeta=100):
    """Largest r with: every M >= Mmin violates Theorem A (positive side), Delta from 2^-8725 H^-4.05445."""
    phi = math.log2(3)
    def rhs(M, r):
        log2_inv_delta = 8725 + 4.05445 * math.log2(1.585 * M + 1)
        log2_xmin = math.log2(M) - math.log2(3) + log2_inv_delta
        return 1.0786 * phi ** r * (log2_xmin + 1 + logbeta)
    r = 1
    while all(M > rhs(M, r + 1) for M in [Mmin * 10 ** e for e in range(0, 12)]):
        r += 1
    print(f"[A4] with M >= {Mmin:,} (Hercher) and |K ln2 - M ln3| > 2^-8725 H^-4.05445:"
          f" no positive cycle factors into <= {r} periodic pieces with all b(v_i) <= 2^{logbeta}")


if __name__ == "__main__":
    KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    NT = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    expA(); expA3(); corollary(); expB(NT); expC(KMAX); expD()
