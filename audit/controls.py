#!/usr/bin/env python3
"""Recompute the entries of Tables 1 and 3 of the paper and the comparison cycles quoted after Table 3.

Every cycle is followed directly in integer arithmetic from the stated element; its period M, the number
K of halvings, g = gcd(K, M), the discrepancy span and the proportion of defects are computed from the
definitions of Section 1.1.  Nothing is read from the certificates.  Standard library only.
"""
from fractions import Fraction as Fr
from math import gcd
import sys


def cycle(q, d, x0, limit=10 ** 4):
    xs, ds, x = [x0], [], x0
    while True:
        t = q * x + d
        v = (t & -t).bit_length() - 1
        x = t >> v
        ds.append(v)
        if x == x0:
            return xs, ds
        xs.append(x)
        if len(xs) > limit:
            raise SystemExit(f"no return from {x0} for {q}x+{d}")


def data(q, d, x0):
    xs, ds = cycle(q, d, x0)
    M, K = len(xs), sum(ds)
    g = gcd(M, K)
    m, k = M // g, K // g
    H, Kj = [0], 0
    for j in range(M - 1):
        Kj += ds[j]
        H.append(m * Kj - (j + 1) * k)
    low = min(H)
    span = Fr(max(H) - low, m)
    alpha = Fr(sum((h - low) // m > 0 for h in H), M)
    least = min(xs, key=abs)
    return least, M, K, g, span, alpha


# Table 1: (q, d, element, M, K, span, alpha)
TABLE1 = [
    (3, 1, 1, 1, 2, Fr(0), Fr(0)), (3, 1, -1, 1, 1, Fr(0), Fr(0)), (3, 1, -5, 2, 3, Fr(1, 2), Fr(0)),
    (3, 1, -17, 7, 11, Fr(17, 7), Fr(4, 7)), (5, 1, 1, 2, 5, Fr(3, 2), Fr(1, 2)),
    (5, 1, 17, 3, 7, Fr(4, 3), Fr(1, 3)), (5, 1, 13, 3, 7, Fr(8, 3), Fr(2, 3)), (7, 1, 1, 1, 3, Fr(0), Fr(0)),
]
# Table 3: d -> [(least element, M)]
TABLE3 = {
    1: [(1, 1)], 5: [(1, 1), (5, 1), (19, 3), (23, 3)], 7: [(5, 2), (7, 1)], 11: [(11, 1)],
    13: [(1, 1), (13, 1), (283, 5), (319, 5)],
    295: [(59, 1), (295, 1), (977, 6), (1085, 6), (1105, 6), (1121, 3), (1213, 6), (1229, 6), (1357, 3)],
    1201: [(1201, 1), (1339, 7)],
}
# cycles quoted for comparison after Table 3: (d, element, span)
OUTSIDE = [(5, 187, Fr(66, 17)), (5, 347, Fr(56, 17)), (13, 211, Fr(12, 5)), (13, 227, Fr(9, 5)),
           (13, 259, Fr(9, 5)), (13, 287, Fr(7, 5))]


def main():
    bad = 0
    for q, d, x0, M, K, span, alpha in TABLE1:
        got = data(q, d, x0)
        ok = got[1:3] == (M, K) and got[4:] == (span, alpha)
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} Table 1: {q}x+{d} through {x0}: M={got[1]} K={got[2]} g={got[3]} "
              f"span={got[4]} alpha={got[5]}")
    n = 0
    for d, rows in TABLE3.items():
        for least, M in rows:
            got = data(3, d, least)
            ok = got[0] == least and got[1] == M and got[4] <= Fr(4, 3)
            bad += not ok
            n += 1
            print(f"{'ok  ' if ok else 'FAIL'} Table 3: 3x+{d} with least element {least}: M={got[1]} span={got[4]}")
    for d, x0, span in OUTSIDE:
        got = data(3, d, x0)
        ok = got[4] == span and span > Fr(4, 3)
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} outside the range: 3x+{d} through {x0}: M={got[1]} span={got[4]}")
    # the rational control of Section 2.1: valuations (3, 1) on 11/7 have g = 2 and 3^m 2^-k = 6 mod 7
    x = Fr(11, 7)
    vals = []
    for _ in range(2):
        t = 3 * x + 1
        v = 0
        while t.numerator % 2 == 0:
            t /= 2
            v += 1
        vals.append(v)
        x = t
    ok = x == Fr(11, 7) and vals == [3, 1] and gcd(2, 4) == 2 and (3 * pow(4, -1, 7)) % 7 == 6
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} Section 2.1: 11/7 returns after valuations {vals}; M=2, K=4, g=2; 3*2^-2 = 6 mod 7")
    if bad:
        sys.exit(f"{bad} entries differ")
    print(f"ALL ENTRIES MATCH ({len(TABLE1)} of Table 1, {n} of Table 3, {len(OUTSIDE)} comparison cycles, 1 control)")


if __name__ == "__main__":
    main()
