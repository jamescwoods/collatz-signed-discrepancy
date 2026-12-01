#!/usr/bin/env python3
"""Independent replay of the census of Section 8 (auditor's own programs).

    python3 census.py [KMAX=30] [--data FILE]

Compiles and runs census.cpp (or reads its output from FILE) and prints
  R1  for each sign of D = 2^K - 3^M, the number of rotation classes whose reduced denominator is at
      most B, next to the number expected if C(w) were uniformly distributed modulo |D|, which is
      n * sum of phi(d)/|D| over the divisors d <= B of |D| for the n classes of each pair (K, M);
  R2  the mean percentile of the span of the classes with b <= 1000 among all classes with the same
      (K, M) (pairs with at least 20 classes), with its standard error; 1/2 is expected without selection;
  R3  the number of classes with b <= 1000 and span at most 3/2, next to the number expected;
  R4  the number of integer classes expected for uniform residues for K <= 400 (no enumeration).
The program enumerates all compositions, so each class is counted M times and the counts are divided
by M; a count that is not a multiple of M stops the program.  Needs g++ and sympy.
"""
from fractions import Fraction as Fr
from math import comb, gcd, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile

from sympy import divisors, totient

HERE = Path(__file__).resolve().parent
BS = (1, 10, 100, 1000, 10 ** 4, 10 ** 5)


def run(kmax):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "census"
        subprocess.run(["g++", "-O2", "-std=c++17", str(HERE / "census.cpp"), "-o", str(exe)], check=True)
        return subprocess.run([str(exe), str(kmax)], check=True, capture_output=True, text=True).stdout


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kmax = int(args[0]) if args else 30
    text = Path(sys.argv[sys.argv.index("--data") + 1]).read_text() if "--data" in sys.argv else run(kmax)
    obs = {1: [0] * 6, -1: [0] * 6}
    exp = {1: [Fr(0)] * 6, -1: [Fr(0)] * 6}
    classes = 0
    hist_all, hist_small, info = {}, {}, {}
    for line in text.splitlines():
        f = line.split()
        if f[0] == "KM":
            K, M, sign, D, total = map(int, f[1:6])
            assert gcd(K, M) == 1 and abs(2 ** K - 3 ** M) == D and (2 ** K > 3 ** M) == (sign == 1)
            counts = list(map(int, f[6:12]))
            assert total % M == 0 and all(c % M == 0 for c in counts), (K, M)
            n = total // M
            classes += n
            info[(K, M)] = (n, D)
            divs = divisors(D)
            for i, B in enumerate(BS):
                obs[sign][i] += counts[i] // M
                exp[sign][i] += Fr(n * sum(int(totient(d)) for d in divs if d <= B), D)
        elif f[0] == "INT":
            K, M = int(f[1]), int(f[2])
            w = list(map(int, f[3:]))
            assert sum(w) == K and len(w) == M
            assert sum(3 ** (M - 1 - k) * 2 ** sum(w[:k]) for k in range(M)) % (2 ** K - 3 ** M) == 0
        elif f[0] in ("ALL", "SMALL"):
            h = {int(p.split(":")[0]): int(p.split(":")[1]) for p in f[3:]}
            (hist_all if f[0] == "ALL" else hist_small)[(int(f[1]), int(f[2]))] = h
    print(f"census of the rational cycles of 3x+1: K <= {kmax}, gcd(K,M) = 1, M < K <= 2M: {classes:,} rotation classes "
          f"in {len(info)} pairs (K,M)")
    print("R1  classes with reduced denominator b <= B: observed / expected for a uniform residue")
    for sign, name in ((1, "D > 0"), (-1, "D < 0")):
        cells = "   ".join(f"B=10^{i}: {obs[sign][i]} / {float(exp[sign][i]):.1f}" for i in range(6))
        print(f"    {name}:  {cells}")
    # the integer classes: recompute their least elements
    found = []
    for line in text.splitlines():
        f = line.split()
        if f[0] == "INT":
            K, M = int(f[1]), int(f[2])
            w = list(map(int, f[3:]))
            x = Fr(sum(3 ** (M - 1 - k) * 2 ** sum(w[:k]) for k in range(M)), 2 ** K - 3 ** M)
            found.append((K, M, int(x)))
    by_class = {}
    for K, M, x in found:
        by_class.setdefault((K, M), []).append(x)
    print("    classes with b = 1: " + "; ".join(
        f"(K,M)=({K},{M}) elements {sorted(v, key=abs)}" for (K, M), v in sorted(by_class.items())))
    # R2 and R3
    pct, flat_obs, flat_exp, small_classes = [], 0, Fr(0), 0
    for (K, M), (n, D) in info.items():
        hs = hist_small.get((K, M), {})
        ns = sum(hs.values())
        if not ns:
            continue
        assert ns % M == 0
        small_classes += ns // M
        ha = hist_all[(K, M)]
        total = sum(ha.values())
        flat_all = sum(c for h, c in ha.items() if 2 * h <= 3 * M)
        flat_obs += Fr(sum(c for h, c in hs.items() if 2 * h <= 3 * M), M)
        flat_exp += Fr(ns, M) * Fr(flat_all, total)
        if n >= 20:
            below = 0
            cum = {}
            for h in sorted(ha):
                cum[h] = (below, below + ha[h])
                below += ha[h]
            for h, c in hs.items():
                lo, hi = cum[h]
                pct += [(lo + hi) / 2 / total] * (c // M)
    mean = sum(pct) / len(pct)
    sd = sqrt(sum((p - mean) ** 2 for p in pct) / len(pct))
    print(f"R2  classes with b <= 1000: {small_classes}; in pairs with at least 20 classes: {len(pct)}; mean span percentile "
          f"{mean:.3f} +- {sd / sqrt(len(pct)):.3f} (1/2 without selection)")
    print(f"R3  classes with b <= 1000 and span <= 3/2: observed {flat_obs}, expected {float(flat_exp):.1f}")
    heuristic()


def heuristic(kmax=400):
    """R4: the number of integer classes expected for uniform residues, the sum of (number of classes)/|D|
    over the pairs with gcd(K, M) = 1, M < K <= 2M, K <= kmax and |D| > 1.  Each term is an exact rational
    rounded to a float; the sums are printed to a few decimals."""
    tot = {1: 0.0, -1: 0.0}
    late = {1: 0.0, -1: 0.0}
    top = []
    for K in range(2, kmax + 1):
        for M in range((K + 1) // 2, K):
            if gcd(K, M) != 1:
                continue
            D = 2 ** K - 3 ** M
            if abs(D) == 1:
                continue
            e = float(Fr(comb(K, M), K * abs(D)))
            sign = 1 if D > 0 else -1
            tot[sign] += e
            if K >= 12:
                late[sign] += e
            top.append((e, K, M, sign))
    top.sort(reverse=True)
    print(f"R4  integer classes expected for uniform residues, K <= {kmax}, |D| > 1: D > 0: {tot[1]:.2f} "
          f"(K >= 12: {late[1]:.3f}); D < 0: {tot[-1]:.2f} (K >= 12: {late[-1]:.3f}); largest terms "
          + ", ".join(f"({K},{M}) {e:.2f}" for e, K, M, _ in top[:4]))


if __name__ == "__main__":
    main()
