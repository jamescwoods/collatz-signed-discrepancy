#!/usr/bin/env python3
"""Exact certificate for Corollary 1.10 of the paper (cycles of 3x+1 made of periodic pieces).

Written during the consolidation of the paper by the auditing system; the Round 19 files of
Claude Opus 5.5 next to this one are unchanged.  Standard library only; all comparisons are between
rational numbers.

Theorem 1.9 gives, for an integer cycle of either sign with M odd terms whose word, read from its
element of least absolute value x_min, is a product of r >= 2 pieces v_i^(n_i):

    M <= c_r L,   c_r = (phi^r - 1)/(phi (phi - 1)),   L = log2( beta (x_min + 3 chi) / 2 ),   phi = log2(3),

where beta bounds the denominators and chi the absolute values of the periodic points of the periods v_i;
for a positive cycle the inequality is strict.  The companion paper gives
|K ln 2 - M ln 3| >= ln(4/3) M^(-4.054323765), hence x_min <= X(M) = M^e / (3 ln(4/3)) for a positive
cycle and x_min <= X(M) + 1/3 for a negative one, with e = 5.054323765.  So a cycle needs

    M <= G(M) = c_r log2( beta (X(M) + s + 3 chi) / 2 ),    s = 0 or 1/3   (M < G(M) when s = 0).

For a lower bound M_0 on M this program certifies  G(M_0) <= M_0  (G(M_0) < M_0 when s = 1/3)  and
c_r e/(M_0 ln 2) < 1.  The second inequality bounds the derivative of G by a number below 1 for M >= M_0,
so no such cycle with M >= M_0 exists.  Upper bounds used: phi < P/Q from 3^Q < 2^P; ln 2 and ln(4/3)
from below by partial sums of 2 atanh(1/3) and 2 atanh(1/7); e <= 91/18 with an 18th root rounded up;
log2 n <= bit_length(n^8)/8.
"""
from fractions import Fraction as Fr
import sys

E = Fr("5.054323765")


def phi_bounds(Q=1 << 16):
    t = 3 ** Q
    P = t.bit_length()
    assert (1 << (P - 1)) < t < (1 << P)
    return Fr(P - 1, Q), Fr(P, Q)


def atanh2_lower(n, terms=40):
    """Lower bound for 2 atanh(1/n) = ln((n+1)/(n-1)): a partial sum of positive terms."""
    return 2 * sum(Fr(1, (2 * k + 1) * n ** (2 * k + 1)) for k in range(terms))


def root18_upper(M0, s=24):
    """A rational number >= M0^(1/18)."""
    target = M0 << (18 * s)
    lo, hi = 1, 1 << (target.bit_length() // 18 + 2)
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** 18 >= target:
            hi = mid
        else:
            lo = mid + 1
    assert lo ** 18 >= target
    return Fr(lo, 1 << s)


def log2_upper(x):
    """A rational number >= log2(x) for a rational x >= 1."""
    n = -(-x.numerator // x.denominator)              # ceiling
    return Fr((n ** 8).bit_length(), 8)


def certified_r(M0, log2_beta, chi, both_signs):
    phi_lo, phi_up = phi_bounds()
    ln2_lo = atanh2_lower(3)
    A_lo = 3 * atanh2_lower(7)                         # 3 ln(4/3) from below
    assert E <= Fr(91, 18)
    X_up = M0 ** 5 * root18_upper(M0) / A_lo           # >= M0^e / (3 ln(4/3))
    if both_signs:
        X_up += Fr(1, 3)
    L_up = log2_beta - 1 + log2_upper(X_up + 3 * chi)
    r = 0
    while True:
        c_up = (phi_up ** (r + 1) - 1) / (phi_lo * (phi_lo - 1))
        size = c_up * L_up < M0 if both_signs else c_up * L_up <= M0
        if size and c_up * E < M0 * ln2_lo:
            r += 1
        else:
            return r, L_up


def main():
    three100 = 3 ** 100
    assert three100 < 2 ** 159
    hyp1, hyp2 = "periods of at most 100 halvings", "b(v) <= 2^100, |x*(v)| <= 2^100"
    rows = [
        ("M_0 = 72000000000", 72 * 10 ** 9, hyp1, 159, three100, False, 41),
        ("M_0 = 72000000000", 72 * 10 ** 9, hyp2, 100, 2 ** 100, False, 41),
        ("M_0 = 137500000000", 1375 * 10 ** 8, hyp1, 159, three100, False, 42),
        ("M_0 = 137500000000", 1375 * 10 ** 8, hyp2, 100, 2 ** 100, False, 43),
        ("M_0 = 16384", 2 ** 14, hyp1, 159, three100, True, 8),
        ("M_0 = 16384", 2 ** 14, hyp2, 100, 2 ** 100, True, 9),
    ]
    bad = 0
    for name, M0, hyp, lb, chi, both, want in rows:
        r, L = certified_r(M0, lb, chi, both)
        bad += r != want
        kind = "cycle of either sign" if both else "positive cycle"
        print(f"{name}; {hyp}: no {kind} is a product of at most {r} pieces (L <= {float(L):.3f})"
              f"{'' if r == want else '  DIFFERS FROM THE PAPER: ' + str(want)}")
    if bad:
        sys.exit("certificate does not match the paper")
    print("Corollary 1.10 certified")


if __name__ == "__main__":
    main()
