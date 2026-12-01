#!/usr/bin/env python3
"""Check that every homogeneous logarithmic bound used in the proof notes of Rounds 7 to 16 is implied
by the three bounds imported from the companion paper (Theorem 1.6 there, display (1) of this paper):

    |k ln 2 - m ln 3| >= ln(4/3) m^(-4.054323765)
    |k ln 2 - m ln 5| >= ln(5/4) m^(-14.518168733)
    |k ln 2 - m ln 7| >= ln(8/7) m^(-32.361637622)        for all integers k and m >= 1.

An older bound has the form  |k ln 2 - m ln q| > A m^(-mu)  for m >= m0.  It is implied by the imported
bound  A1 m^(-mu1)  on that range as soon as  mu >= mu1  and  A m0^(-mu) <= A1 m0^(-mu1):  the ratio of
the two bounds is then nondecreasing in m.  Both conditions are tested with interval arithmetic
(mpmath.iv), and the script fails if either is not certified.

The list below was compiled by reading the notes; the file named with each entry contains the statement.
Bounds that the notes quote with an unspecified threshold (Bondareva, Luchin and Salikhov, exponent
4.116201 for H > H0) occur only in asymptotic statements of Rounds 7 to 9, which no theorem of the paper
uses; they are not in the list.
"""
from fractions import Fraction as Fr
import sys

from mpmath import iv

iv.prec = 200

NEW = {3: (iv.log(iv.mpf(4) / 3), Fr("4.054323765")),
       5: (iv.log(iv.mpf(5) / 4), Fr("14.518168733")),
       7: (iv.log(iv.mpf(8) / 7), Fr("32.361637622"))}

NAME = {3: "ln(4/3)", 5: "ln(5/4)", 7: "ln(8/7)"}
LN43 = NAME[3]
# (q, where stated, prefactor A, exponent mu, log2 of the least m of the range, remark)
#   A is a string: "2^-K", "ln(4/3)", "ln(5/4)", "ln(8/7)", "1", "1/5", or "2^-K*4^-mu" for (4m)^-mu.
OLD = [
    (3, "round7/effective7.md (Rhin's exponent 13.3, used as (2M)^-13.3)", "2^-13.3", "13.3", 0, ""),
    (3, "round7/pade7.md", "2^-129", "23/2", 0, ""),
    (3, "round7/pade_uniform7.md", "1", "10", 1, "stated for M >= 2"),
    (3, "round8/pade8.md", "2^-11259", "1123/145", 262144, "stated for m >= 2^262144"),
    (3, "round9/aux9.md", "2^-73", "168746/40845", 0, ""),
    (3, "round11/payoff11.md (row of logplus11)", "2^-8262", "4.114251", 0, ""),
    (3, "round11/logpref11.md, cross11.md", LN43, "4.11418", 0, ""),
    (3, "round12/pay/proof.md", LN43, "4.11072", 0, ""),
    (3, "round13/payoff/proof.md", LN43, "4.05493", 0, ""),
    (3, "round14/collatz/proof.md, round15/signedtail/tail_proof.md", LN43, "4.054323765", 0,
     "the imported bound itself"),
    (5, "round11/logfive11.md, fivecycle11.md, runs11.md", "2^-16791", "14.5902", 0, ""),
    (5, "round11/logfive11.md (second form)", "2^-3728", "14.6984", 0, ""),
    (5, "round12/pay/proof.md (cap X < 4 m^15.655)", "1/5", "14.655", 4194304, "used for log2 m >= 2^22"),
    (5, "round14/collatz/proof.md (cap X < 4 m^15.518735351)", "1/5", "14.518735351", 4194304,
     "used for log2 m >= 2^22"),
    (7, "round15/sevencycles/proof.md", "2^-206737*4^-116.847110", "116.847110", 0, ""),
    (7, "round16/cycles/proof.md", "ln(8/7)", "32.365536663", 16777216, "stated for m >= 2^(2^24)"),
]


def log2_prefactor(a, mu):
    """Interval for log2 of the prefactor."""
    if a == "1":
        return iv.mpf(0)
    if a == "1/5":
        return -iv.log(5) / iv.log(2)
    if a.startswith("ln("):
        num, den = a[3:-1].split("/")
        return iv.log(iv.log(iv.mpf(int(num)) / int(den))) / iv.log(2)
    if "*4^-" in a:
        k = Fr(a.split("*")[0][3:])
        return -(iv.mpf(k.numerator) / k.denominator) - 2 * (iv.mpf(mu.numerator) / mu.denominator)
    assert a.startswith("2^-"), a
    k = Fr(a[3:])
    return -(iv.mpf(k.numerator) / k.denominator)


def main():
    bad = 0
    for q, where, a, mu_s, j0, remark in OLD:
        a1, mu1 = NEW[q]
        mu = Fr(mu_s)
        exponent_ok = mu >= mu1
        # log2 of (old bound) - log2 of (new bound) at m = 2^j0, as an interval; must be <= 0
        # (an identical prefactor cancels exactly)
        pref = iv.mpf(0) if a == NAME[q] else log2_prefactor(a, mu) - iv.log(a1) / iv.log(2)
        diff = pref - (iv.mpf((mu - mu1).numerator) / (mu - mu1).denominator) * j0
        value_ok = diff.b <= 0
        ok = exponent_ok and value_ok
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} q={q}  A={a:<24s} mu={mu_s:<13s} m>=2^{j0:<9d} "
              f"log2(old/new) at the least m <= {float(diff.b):.6g}   {where}{'; ' + remark if remark else ''}")
    if bad:
        sys.exit(f"{bad} bounds are NOT implied")
    print(f"ALL {len(OLD)} OLDER BOUNDS ARE IMPLIED BY THE IMPORTED BOUNDS")


if __name__ == "__main__":
    main()
