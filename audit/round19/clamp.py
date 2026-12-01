#!/usr/bin/env python3
"""Independent checks of Section 7 of the paper (auditor's own program; exact arithmetic).

    python3 clamp.py

1. The block identity (Lemma 7.1) on random words and cuts, for q = 3, 5, 7.
2. The two congruences of Lemma 7.2 and the nonvanishing condition, on every block that starts or ends
   at every element of the known integer cycles and of random rational cycles (blocks up to two laps).
3. Theorem 1.9 in the form proved in the paper, on random rational cycles read from every element:
   the chain 2^(K_i) <= U_i, U_(i+1) <= U_i^phi + beta b' chi, V_(i+1) <= V_i^phi, the bounds for K and M,
   and the congruence modulo 2 q^(M_r) at the first element (the last piece ends there).
4. Corollary 1.10: the largest number r of pieces excluded, by interval arithmetic, for each hypothesis
   on the periods and each lower bound M_0 for the number of odd terms; the same computation with the
   constants of the Round 19 memo, which gives its value 34.
5. Two-piece words v^n u^m with n, m <= 60: the closed form of Section 7.4 for the periodic point, the
   integer cycles among them, and how many satisfy the necessary condition (5) of the paper.
Nothing is read from certificates/.  Needs mpmath.
"""
from fractions import Fraction as Fr
from math import gcd
import random
import sys

from mpmath import iv, mp, mpf, log

mp.dps = 60
iv.prec = 300


def C_of(w, q):
    M, d, C = len(w), 0, 0
    for k, a in enumerate(w):
        C += q ** (M - 1 - k) << d
        d += a
    return C


def fixed_point(w, q):
    return Fr(C_of(w, q), 2 ** sum(w) - q ** len(w))


def cycle(w, q):
    """Elements of the rational cycle with valuation word w, starting with the fixed point of w."""
    x = fixed_point(w, q)
    xs = []
    for a in w:
        xs.append(x)
        x = (q * x + 1) / 2 ** a
    assert x == xs[0]
    return xs


def word_of(x0, q, limit=10 ** 5):
    x, xs, w = Fr(x0), [], []
    for _ in range(limit):
        xs.append(x)
        y = q * x + 1
        a = (y.numerator & -y.numerator).bit_length() - 1
        x = y / 2 ** a
        w.append(a)
        if x == xs[0]:
            return xs, w
    raise SystemExit("no return")


def primitive(v):
    n = len(v)
    return not any(n % t == 0 and v == v[:t] * (n // t) for t in range(1, n))


def pieces(w, P):
    """Greedy factorization into pieces v^n with v primitive of length at most P (longest piece first)."""
    out, i, L = [], 0, len(w)
    while i < L:
        best = (1, tuple(w[i:i + 1]), 1)
        for p in range(1, P + 1):
            if i + p > L:
                break
            v = tuple(w[i:i + p])
            if not primitive(v):
                continue
            n = 1
            while i + (n + 1) * p <= L and tuple(w[i + n * p:i + (n + 1) * p]) == v:
                n += 1
            if n * p > best[0]:
                best = (n * p, v, n)
        out.append((best[1], best[2]))
        i += best[0]
    return out


def identity(rng):
    bad = n = 0
    for q in (3, 5, 7):
        for _ in range(2000):
            L = rng.randint(2, 30)
            w = [rng.choice([1, 1, 1, 2, 2, 3, 4, 5]) for _ in range(L)]
            r = rng.randint(1, min(L, 8))
            cuts = sorted(rng.sample(range(1, L), r - 1))
            blocks = [w[a:b] for a, b in zip([0] + cuts, cuts + [L])]
            K, M = sum(w), L
            D = 2 ** K - q ** M
            y = [fixed_point(B, q) for B in blocks]
            total, kpre, msuf = Fr(0), 0, M
            for i, B in enumerate(blocks):
                total += (y[i - 1] - y[i]) * (2 ** kpre * q ** msuf)
                kpre += sum(B)
                msuf -= len(B)
            n += 1
            bad += (y[-1] + total / D) != fixed_point(w, q)
    print(f"1. block identity: {n} random words and cuts for q = 3, 5, 7: {bad} mismatches")
    return bad


def congruences(rng):
    tests = [(1, 3), (-1, 3), (-5, 3), (-17, 3), (1, 5), (13, 5), (17, 5), (1, 7),
             (Fr(19, 5), 3), (Fr(23, 5), 3), (Fr(11, 7), 3)]
    for _ in range(60):
        w = [rng.choice([1, 1, 1, 2, 2, 3, 4]) for _ in range(rng.randint(3, 14))]
        q = rng.choice([3, 5, 7])
        tests.append((fixed_point(w, q), q))
    ok = bad = zero_ok = 0
    for x0, q in tests:
        xs, w = word_of(x0, q)
        M = len(w)
        for s in range(M):
            y = xs[s]
            for j in range(1, 2 * M + 1):
                ending = [w[(s - j + i) % M] for i in range(j)]
                starting = [w[(s + i) % M] for i in range(j)]
                for B, modulus in ((ending, q ** j), (starting, 2 ** (sum(starting) + 1))):
                    f = fixed_point(B, q)
                    N = f.denominator * y.numerator - f.numerator * y.denominator
                    if j % M == 0:
                        zero_ok += N == 0
                        bad += N != 0
                    elif N != 0 and N % modulus == 0:
                        ok += 1
                    else:
                        bad += 1
    print(f"2. congruences of Lemma 7.2 on {len(tests)} cycles (integer and rational), blocks up to two laps: "
          f"{ok} hold, {bad} fail; the difference vanishes exactly for whole laps ({zero_ok} cases)")
    return bad


def theorem(rng):
    worstK = worstM = mpf(0)
    bad = cases = 0
    for trial in range(1500):
        q = rng.choice([3, 3, 3, 5, 7])
        phi = log(q) / log(2)
        w0 = [rng.choice([1, 1, 1, 2, 2, 3, 4]) for _ in range(rng.randint(4, 36))]
        xs0 = cycle(w0, q)
        M = len(w0)
        if len(set(xs0)) < M:
            continue                                  # not primitive
        bprime = xs0[0].denominator
        for s in range(M):
            w = w0[s:] + w0[:s]
            xs = xs0[s:] + xs0[:s]
            pcs = pieces(w, 4)
            r = len(pcs)
            if r < 2:
                continue
            cases += 1
            fp = [fixed_point(list(v), q) for v, n in pcs]
            beta = max(f.denominator for f in fp)
            chi = max(abs(f) for f in fp)
            pos, U = 0, []
            for (v, n), f in zip(pcs, fp):
                y = xs[pos]
                Ki = n * sum(v)
                N = f.denominator * y.numerator - f.numerator * y.denominator
                if N == 0 or N % 2 ** (Ki + 1):
                    bad += 1
                Ui = Fr(beta * bprime, 2) * abs(y - f)
                if 2 ** Ki > Ui:
                    bad += 1
                U.append(Ui)
                pos += n * len(v)
            for i in range(r - 1):
                # U_(i+1) <= U_i^phi + beta b' chi  and  V_(i+1) <= V_i^phi, with V = U + beta b' chi
                s_ = beta * bprime * chi
                if mpf(U[i + 1].numerator) / U[i + 1].denominator > (mpf(U[i].numerator) / U[i].denominator) ** phi + mpf(s_.numerator) / s_.denominator + mpf(10) ** -40:
                    bad += 1
                V0, V1 = U[i] + s_, U[i + 1] + s_
                if log(mpf(V1.numerator) / V1.denominator) > phi * log(mpf(V0.numerator) / V0.denominator) + mpf(10) ** -40:
                    bad += 1
            L = log(mpf(beta * bprime) * (abs(xs[0]) + 3 * chi) / 2) / log(2)
            K = sum(w)
            boundK = L * (phi ** r - 1) / (phi - 1)
            # the last piece ends at the first element: modulus q^(M_r)
            v, n = pcs[-1]
            f = fp[-1]
            N = f.denominator * xs[0].numerator - f.numerator * xs[0].denominator
            if N == 0 or N % (2 * q ** (n * len(v))):
                bad += 1
            Lprime = log(mpf(beta * bprime) * (abs(xs[0]) + chi) / 2) / log(2)
            boundM = L * (phi ** (r - 1) - 1) / (phi - 1) + Lprime / phi
            if K > boundK or M > boundM:
                bad += 1
            worstK = max(worstK, K / boundK)
            worstM = max(worstM, M / boundM)
    print(f"3. Theorem 1.9 on {cases} factorizations of random rational cycles (q = 3, 5, 7; every starting element): "
          f"{bad} violations; largest K/bound {float(worstK):.3f}, largest M/bound {float(worstM):.3f}")
    return bad


def r_max(M0, e, log2_beta, log2_chi, pref, both_signs):
    """Largest r with c_r L(M0) <= M0 (strictly below when both signs are covered) and c_r e / (M0 ln 2) < 1,
    c_r = (phi^r - 1)/(phi (phi - 1)).  pref is an interval for the constant A in x_min <= M^e / A (+ 1/3 for
    negative cycles)."""
    phi = iv.log(3) / iv.log(2)
    X = iv.mpf(M0) ** iv.mpf(e) / pref
    if both_signs:
        X = X + iv.mpf(1) / 3
    L = iv.mpf(log2_beta) - 1 + iv.log(X + 3 * iv.mpf(2) ** iv.mpf(log2_chi)) / iv.log(2)
    r = 0
    while True:
        c = (phi ** (r + 1) - 1) / (phi * (phi - 1))
        size = (c * L).b < M0 if both_signs else (c * L).b <= M0
        if not (size and (c * iv.mpf(e) / (M0 * iv.log(2))).b < 1):
            return r, float(L.b)
        r += 1


def corollary():
    bad = 0
    e = "5.054323765"                                   # 1 + 4.054323765
    A = 3 * iv.log(iv.mpf(4) / 3)                       # x_min <= M^e / (3 ln(4/3))
    up = "158.4963"                                     # an upper bound for log2(3^100) = 158.49625...
    assert 3 ** 1000000 < 2 ** 1584963                  # the same bound, exactly
    h24 = "M_0 = 7.2e10 (Hercher, Corollary 24)"
    h29 = "M_0 = 1.375e11 (Hercher, Corollary 29, with the verification to 2^71)"
    own = "M_0 = 2^14 (Section 2.6 of this paper; no external input; either sign)"
    hyp1, hyp2 = "periods with at most 100 halvings", "b(v) <= 2^100 and |x*(v)| <= 2^100"
    rows = [(h24, 72 * 10 ** 9, hyp1, up, up, False, 41), (h24, 72 * 10 ** 9, hyp2, 100, 100, False, 41),
            (h29, 1375 * 10 ** 8, hyp1, up, up, False, 42), (h29, 1375 * 10 ** 8, hyp2, 100, 100, False, 43),
            (own, 2 ** 14, hyp1, up, up, True, 8), (own, 2 ** 14, hyp2, 100, 100, True, 9)]
    print("4. Corollary 1.10: largest r such that no cycle is, read from its least element, a product of at most r pieces")
    for name, M0, hyp, lb, lc, both, want in rows:
        r, L = r_max(M0, e, lb, lc, A, both)
        flag = "" if r == want else f"   DIFFERS from the paper ({want})"
        bad += r != want
        print(f"   {name}; {hyp}: r = {r}  (L <= {L:.3f}){flag}")
    # the same with M_0 = 72,057,431,991, the value used in the memo
    r, _ = r_max(72057431991, e, up, up, A, False)
    print(f"   M_0 = 72,057,431,991 (the value of the memo); {hyp1}: r = {r}")
    bad += r != 41
    # the computation of the memo: M < 1.0786 phi^r (log2 x_min + 1 + 100), x_min from 2^-8725 H^-4.05445
    phi = mp.log(3) / mp.log(2)

    def memo_rhs(M, r):
        log2_inv_delta = 8725 + mpf("4.05445") * mp.log(mpf("1.585") * M + 1) / mp.log(2)
        log2_xmin = mp.log(M) / mp.log(2) - mp.log(3) / mp.log(2) + log2_inv_delta
        return mpf("1.0786") * phi ** r * (log2_xmin + 1 + 100)

    r = 1
    while all(M > memo_rhs(M, r + 1) for M in [72057431991 * 10 ** k for k in range(12)]):
        r += 1
    print(f"   with the constants of the memo (2^-8725 H^-4.05445, M >= 72,057,431,991, 1.0786 phi^r): r = {r} (memo: 34)")
    bad += r != 34
    return bad


def templates():
    pairs = [((1,), (2,)), ((1, 2), (1, 2, 2)), ((1, 1, 2), (2,)), ((1,), (1, 2, 2)),
             ((1, 2), (3,)), ((1,), (1, 3)), ((1, 1, 2), (1, 2, 1, 2, 2))]
    print("5. two-piece words v^n u^m, 1 <= n, m <= 60 (q = 3): instances, integer cycles, and words that satisfy the")
    print("   necessary condition (5): |D| <= |x*(u) - x*(v)| min(b(u) |D_1|, b(v) |D_2|) / 2")
    bad = 0
    for v, u in pairs:
        fv, fu = fixed_point(list(v), 3), fixed_point(list(u), 3)
        Kv, Mv, Ku, Mu = sum(v), len(v), sum(u), len(u)
        delta = abs(fu - fv)
        inst = integer = survive = 0
        left = []
        for n in range(1, 61):
            for m in range(1, 61):
                w = list(v) * n + list(u) * m
                y = fixed_point(w, 3)                     # the element where u^m ends and v^n starts
                K1, M1, K2, M2 = n * Kv, n * Mv, m * Ku, m * Mu
                D, D1, D2 = 2 ** (K1 + K2) - 3 ** (M1 + M2), 2 ** K1 - 3 ** M1, 2 ** K2 - 3 ** M2
                # the closed form of Section 7.4 and the decomposition of D
                if y - fu != (fu - fv) * 3 ** M2 * (3 ** M1 - 2 ** K1) / D or D != 2 ** K2 * D1 + 3 ** M1 * D2:
                    bad += 1
                inst += 1
                is_int = y.denominator == 1
                integer += is_int
                cond = 2 * abs(D) <= delta * min(fu.denominator * abs(D1), fv.denominator * abs(D2))
                # the same condition through the two congruences at the two junctions
                y2 = fixed_point(list(u) * m + list(v) * n, 3)
                direct = (2 * 3 ** M2 <= abs(fu.denominator * y - fu.numerator)
                          and 2 * 3 ** M1 <= abs(fv.denominator * y2 - fv.numerator))
                if cond != direct:
                    bad += 1
                if cond:
                    survive += 1
                    left.append((n, m))
                elif is_int:
                    bad += 1                              # an integer cycle always satisfies the condition
        print(f"   v={v} u={u}: {inst} instances, {integer} integer, {survive} satisfy (5) {left[:6]}")
    return bad


def main():
    rng = random.Random(19)
    bad = identity(rng) + congruences(rng) + theorem(rng) + corollary() + templates()
    if bad:
        sys.exit(f"{bad} PROBLEMS")
    print("ALL CHECKS OF SECTION 7 PASSED")


if __name__ == "__main__":
    main()
