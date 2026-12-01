#!/usr/bin/env python3
"""Check the constants printed in the paper against the reference transcripts of the certificates.

For each statement the script checks three things: that the constant occurs in tex/paper.md as listed
here; that the reference transcript named for it contains the line that certifies it; and, where the
transcript prints a rational number, that it equals the decimal printed in the paper.  The transcripts
are the outputs that verify.py reproduces.  Standard library only.
"""
from fractions import Fraction as Fr
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
PAPER = (ROOT / "tex" / "paper.md").read_text(encoding="utf-8").replace("{,}", ",")
ABSTRACT = (ROOT / "tex" / "abstract.md").read_text(encoding="utf-8")
C = ROOT / "certificates"

R14 = "round14/collatz/transcript.txt"
R15T = "round15/signedtail/run.txt"
R16 = "round16/cycles/verification.txt"
LOW = "round14/collatz/low_period/replay.out"
SEV = "round16/cycles/finite_replay.txt"
R19 = "round19/collatz_round19_results.txt"
R19C = "round19/corollary19.out"

# (statement, strings of the paper, [(transcript, regular expression)], [(rational in the transcript, decimal)])
ROWS = [
    ("Theorem 1.2: width 1.435618, 369 bits (positive cycles)", ["1.435618", "| 369 |"],
     [(R14, r"classical 217809/500000 202173/40000 .*bits by row \[[\d, ]*\b369\b")],
     [("217809/500000", "0.435618"), ("202173/40000", "5.054325")]),
    ("Theorem 1.2: width 1.43555, 15,595 bits", ["1.43555", "15,595"],
     [(R14, r"classical 8711/20000 202173/40000 .*bits by row \[[\d, ]*\b15595\b")], [("8711/20000", "0.43555")]),
    ("Theorem 1.2: the same two rows for negative cycles; 4,096 sign checks", ["$4,096$ combinations"],
     [(R15T, r"classical 217809/500000 .*\b369\b"), (R15T, r"classical 8711/20000 .*\b15595\b"),
      (R15T, r"opposite-sign four-time residue checks 4096"), (R15T, r"height exponents 5\.054325")], []),
    ("Theorem 1.3: width 1.52885, 143 bits", ["1.52885", "| 143 |", "15.518737", "$4{,}095$ and $4{,}096$".replace("{,}", ",")],
     [(R14, r"five 10577/20000 cap 15518737/1000000 block 4096 .* certified bits 143")],
     [("10577/20000", "0.52885"), ("15518737/1000000", "15.518737")]),
    ("Theorem 1.3: width 1.52865, 8,825 bits", ["1.52865", "8,825"],
     [(R14, r"five 10573/20000 cap 15518737/1000000 block 3072 .* certified bits 8825")], [("10573/20000", "0.52865")]),
    ("Theorem 1.4: width 1.5591, 2,107 bits", ["1.5591", "2,107", "33.366"],
     [(R16, r"width 15591/10000 cap 16683/500 block 4096 bits 2107 ")], [("15591/10000", "1.5591"), ("16683/500", "33.366")]),
    ("Theorem 1.4: widths 1.559, 1.5588 and 1.55", ["22,959", "161,768", "5,912,680", "1.5588"],
     [(R16, r"width 1559/1000 cap 16683/500 block 2048 bits 22959 "),
      (R16, r"width 3897/2500 cap 16683/500 block 2048 bits 161768 "),
      (R16, r"width 31/20 cap 16683/500 block 512 bits 5912680 ")], [("3897/2500", "1.5588"), ("31/20", "1.55")]),
    ("Theorem 1.5: the cycles of 3x+d",
     ["| 5 | 1, 5, 19, 23 | 1, 1, 3, 3 |", "| 7 | 5, 7 | 2, 1 |", "| 11 | 11 | 1 |", "| 13 | 1, 13, 283, 319 | 1, 1, 5, 5 |",
      "| 295 | 59, 295, 977, 1085, 1105, 1121, 1213, 1229, 1357 | 1, 1, 6, 6, 6, 3, 6, 6, 3 |", "| 1201 | 1201, 1339 | 1, 7 |"],
     [("round10/classify10.out", r"d 5 complete set .* \[\(1, 1\), \(5, 1\), \(19, 3\), \(23, 3\)\]"),
      ("round10/classify10.out", r"d 7 complete set .* \[\(5, 2\), \(7, 1\)\]"),
      ("round10/classify10.out", r"d 11 complete set .* \[\(11, 1\)\]"),
      ("round10/classify10.out", r"d 13 complete set .* \[\(1, 1\), \(13, 1\), \(283, 5\), \(319, 5\)\]"),
      ("round10/classify10.out", r"d 295 complete set .* \[\(59, 1\), \(295, 1\), \(977, 6\), \(1085, 6\), \(1105, 6\), "
                                 r"\(1121, 3\), \(1213, 6\), \(1229, 6\), \(1357, 3\)\]"),
      ("round10/classify10.out", r"d 1201 complete set .* \[\(1201, 1\), \(1339, 7\)\]")], []),
    ("Theorem 1.5 and Section 4: period ceilings and caps",
     ["M\\le15601", "$975$ reduced periods", "$M\\le294$, $506$, $198$, $169$, $478$ and $479$", "390,565", "96,390", "10,497"],
     [("round10/period10.out", r"surviving reduced periods 975 max full-period bound and reduced period \(15601, 15601\)"),
      ("round10/period10.out", r"d 5 M <= 294 "), ("round10/period10.out", r"d 7 M <= 506 "),
      ("round10/period10.out", r"d 11 M <= 198 "), ("round10/period10.out", r"d 13 M <= 169 "),
      ("round10/period10.out", r"d 295 M <= 478 "), ("round10/period10.out", r"d 1201 M <= 479 "),
      ("round10/period10.out", r"continued-fraction bands for all b<=1201: 102 "),
      ("round10/period10.out", r"surplus \(bits\) 96390 10497"),
      ("round10/classify10.out", r"reduced b 1201 full period cap 479 minimum numerator cap 390565 ")], []),
    ("Remark 4.1: denominators", ["1.353", "2^{-2^{96}}", "2^{2^{95}}", "1.35957", "2^{-2^{146}}"],
     [("round10/den10.out", r"gamma=27/20; M>=2\^\(2\^95\) implies b>M\^gamma; every M satisfies b>2\^\(-2\^96\)\*M\^gamma"),
      ("round10/den10.out", r"additional G=1\.353; raw surpluses in millionths \[[\d, ]*\b4764\b"),
      ("round11/payoff11.out", r"effective b exponent 135957/100000 raw millionths per seven slabs ")], [("135957/100000", "1.35957")]),
    ("Theorem 1.6 (1): 0.08501 + 0.12388 v and 0.08428 + 0.12423 v", ["0.08501+0.12388", "0.08428+0.12423"],
     [(R14, r"q3 complementary D > 8501/100000 \+ 3097/25000 log_m\(g\)"),
      (R14, r"q3 unrestricted D > 2107/25000 \+ 12423/100000 log_m\(g\)")],
     [("8501/100000", "0.08501"), ("3097/25000", "0.12388"), ("2107/25000", "0.08428"), ("12423/100000", "0.12423")]),
    ("Theorem 1.6 (2) and Theorem 1.8 for 5x+1", ["0.02873", "0.02146", "0.01822"],
     [(R14, r"q5 alpha2 alpha3 Delta 1073/50000 911/50000 2873/100000 tail bits \[1615, 2040, 3596\]")],
     [("2873/100000", "0.02873"), ("1073/50000", "0.02146"), ("911/50000", "0.01822")]),
    ("Theorem 1.6 (3): 7x+1", ["0.01386814+0.01723559", "0.01384852+0.01768916"],
     [(R16, r"Fraction\(693407, 50000000\), Fraction\(1723559, 100000000\)"),
      (R16, r"Fraction\(346213, 25000000\), Fraction\(442229, 25000000\)")],
     [("693407/50000000", "0.01386814"), ("1723559/100000000", "0.01723559"), ("346213/25000000", "0.01384852"),
      ("442229/25000000", "0.01768916")]),
    ("Proposition 1.7: the countermodel", ["0.083947", "0.310070", "0.100970", "0.291"],
     [("round11/transfer11.out", r"legal binary law: upper mean and lower entropy rate in millionths 83947 310070"),
      ("round11/transfer11.out", r"pressure upper millionths, seam upper millionths 2048 128 5/2 100970 290528")], []),
    ("Theorem 1.8: positive cycles of 3x+1", ["0.0670<\\alpha<0.9330", "\\alpha>0.0654", "$\\alpha>0.0694$, $0.080$ and $0.122$"],
     [("round10/sparse10.out", r"^2 139/1250 67/1000 "), ("round10/sparse10.out", r"^8/5 1343/10000 347/5000 "),
      ("round10/trade10.out", r"^3 0\.10 \.0654 "), ("round10/trade10.out", r"^1\.5 \.080 "),
      ("round10/trade10.out", r"^1\.45 \.122 "), ("round10/trade10.out", r"^3 0\.10 \.0654 307773 322022"),
      ("round10/sparse10.out", r"exact nonuniform ternary cut, mass and repair comparisons: 2178")],
     [("67/1000", "0.0670"), ("347/5000", "0.0694")]),
    ("Theorem 1.8: negative cycles of 3x+1", ["\\alpha>0.0687", "\\alpha>0.06745"],
     [(R15T, r"occupancy 1 alpha 687/10000 upper rate per million 313287 available 313530"),
      (R15T, r"occupancy 2 alpha 1349/20000 upper rate per million 313354 available 313530")],
     [("687/10000", "0.0687"), ("1349/20000", "0.06745")]),
    ("Theorem 1.8: 7x+1", ["0.01050729", "0.00930751", "0.00929206"],
     [(R16, r"\(1, Fraction\(1050729, 100000000\), "), (R16, r"\(2, Fraction\(930751, 100000000\), "),
      (R16, r"\(3, Fraction\(464603, 50000000\), ")],
     [("1050729/100000000", "0.01050729"), ("930751/100000000", "0.00930751"), ("464603/50000000", "0.00929206")]),
    ("Sections 2.6 and 3.1: finite periods for 3x+1", ["285,820,186", "9,224,083", "$558$ rows", "$102$ bands"],
     [(LOW, r"classical reduced m<2\^14: x_min cap 285820186 direct odd starts 9224083 all descend"),
      (LOW, r"individual rows at beta<=\.44: 558 1 "),
      (LOW, r"support span 1\.440 through log2\(m\)= 33554432")], []),
    ("Sections 2.6 and 3.2: finite periods for 3x-1",
     ["212,968,215", "48,385,614", "$258$ steps", "74,650,739,643,179,983", "$107$ individual rows", "43,029"],
     [("round15/signed/finite.out", r"minimum cap and record exponents \(212968215, 16266, 25781\)"),
      ("round15/signed/finite.out", r"individual candidate rows, exceptional width cells, \(max ell,m,k\) 107 0 "),
      ("round15/signed/finite.out", r"medium bands, end log2\(m\), .* 102 262144 "),
      ("round15/signed/finite.out", r"long absolute-CF bands, end log2\(m\), minimum width information margin bits 12 33554432 43029"),
      ("round15/signed/minimum.out", r"odd minima through 1500000000 live residues 2114 direct 48385614 largest stopping time 258 "
                                     r"largest intermediate 74650739643179983")], []),
    ("Sections 2.6 and 3.3: finite periods for 5x+1", ["$307$ pairs", "leaves $14$", "22,235", "$276$ bands", "21,916", "480,311,056"],
     [(LOW, r"small binary determinant candidates, cell survivors, rank-zero starts, largest surviving m 307 14 22235 97879"),
      (LOW, r"cycles \(m,k,odd minimum\) with span<=2 for m<2\^128 \[\(2, 5, 1\), \(3, 7, 17\)\]"),
      (LOW, r"minimum cap, period cap, maximum-state cap 2738 21916 480311056"),
      ("round11/fivecycle11.out", r"CF bands through 2\^262144, wide binary bands, .* 276 252 "),
      (LOW, r"q5 last endpoint log2 m 4194304 ")], []),
    ("Sections 2.6, 3.4 and 5: finite periods for 7x+1",
     ["$31$ pairs", "$40$ starts", "largest period $571$", "$57$ bands", "$50$ long bands", "$618$, $9,893$ and $97,871,449$"],
     [(SEV, r"baseline candidates, phase survivors, starts, maximum surviving period 31 4 40 571"),
      (SEV, r"minimum, period, maximum caps; all returns 618 9893 97871449 \[\(1, 1\)\]"),
      (SEV, r"checked up to log2\(m\) = 2048 with 57 bands"),
      (SEV, r"independent directed CF rows 42 band ends 2048 4194304 "),
      (SEV, r"independent directed CF rows 8 band ends 4194304 16777216 ")], []),
    ("Section 3.3: the stencils for 5x+1", ["$v=2,4,6,8,10,12,16,\\dots$", "$h=55$ and $D=32768$"],
     [("round12/pay/peel12.out", r"l2 masses \[1, 2, 4, 6, 8, 10, 12, 16, 16, 20, 24, 28, 36, 44, 52\]")], []),
    ("Section 9: the earlier widths", ["1.42918", "1.4300", "1.43536", "1.525", "1.182"],
     [("round11/payoff11.out", r"integer beta 21459/50000 ordinary slab margins"),
      ("round12/pay/pay_three.out", r"q3 span 1\.4300 guarded margins: "),
      ("round13/payoff/tail_costs.out", r"P, beta, min bits, row: 505493/100000 2721/6250 5993 10"),
      ("round12/pay/peel12.out", r"beta 0\.525 cap 15\.65501 minimum guarded entropy margin 2252 "),
      ("round15/sevencycles/result.txt", r"width 591/500 cap 117897/1000 block 2048 bits 1801661 ")],
     [("21459/50000", "0.42918"), ("2721/6250", "0.43536"), ("591/500", "1.182")]),
    ("Corollary 1.10 and Table 5: the numbers of pieces",
     ["at most $41$ periodic pieces", "at most $8$ such pieces", "| positive | 41 | 41 |", "| positive | 42 | 43 |",
      "| either sign | 8 | 9 |", "5.054323765", "at most $38$ periodic pieces"],
     [(R19C, r"^M_0 = 72000000000; periods of at most 100 halvings: no positive cycle is a product of at most 41 pieces"),
      (R19C, r"^M_0 = 72000000000; b\(v\) <= 2\^100, \|x\*\(v\)\| <= 2\^100: no positive cycle is a product of at most 41 pieces"),
      (R19C, r"^M_0 = 137500000000; periods of at most 100 halvings: no positive cycle is a product of at most 42 pieces"),
      (R19C, r"^M_0 = 137500000000; b\(v\) <= 2\^100, \|x\*\(v\)\| <= 2\^100: no positive cycle is a product of at most 43 pieces"),
      (R19C, r"^M_0 = 16384; periods of at most 100 halvings: no cycle of either sign is a product of at most 8 pieces"),
      (R19C, r"^M_0 = 16384; b\(v\) <= 2\^100, \|x\*\(v\)\| <= 2\^100: no cycle of either sign is a product of at most 9 pieces"),
      (R19C, r"^Corollary 1\.10 certified$")], []),
    ("Section 7.4: the two-piece words of Round 19", ["$25,200$ words", "spans go up to $60$"],
     [(R19, r"^    \(1,\)     \(2,\)          3600       1 "), (R19, r"^    \(1, 2\)   \(3,\)          3600       0 .* 60\.0 "),
      (R19, r"^\[A4\] .* no positive cycle factors into <= 34 periodic pieces with all b\(v_i\) <= 2\^100")], []),
    ("Section 8.1 and Table 6: the census",
     ["20,528,530", "| $1$ | 1 | 2.6 | 2 | 1.9 |", "| $10$ | 5 | 5.1 | 2 | 2.2 |", "| $10^2$ | 30 | 28.7 | 16 | 16.3 |",
      "| $10^3$ | 116 | 108.3 | 190 | 184.2 |", "| $10^4$ | 1,019 | 1,010.8 | 3,048 | 3,066.1 |",
      "| $10^5$ | 12,150 | 12,321.6 | 3,877 | 3,871.0 |", "$0.496\\pm0.017$", "$269$", "$37.2$", "$2.41$", "$1.28$", "$0.92$"],
     [(R19, r"^\[C\] census q=3, K<=30: 20,528,530 rotation classes"),
      (R19, r"D>0 \(3x\+1 side\): B=1     :      1/      2\.6  B=10    :      5/      5\.1  B=100   :     30/     28\.7  "
            r"B=1000  :    116/    108\.3  B=10000 :   1019/   1010\.8  B=100000:  12150/  12321\.6"),
      (R19, r"D<0 \(3x-1 side\): B=1     :      2/      1\.9  B=10    :      2/      2\.2  B=100   :     16/     16\.3  "
            r"B=1000  :    190/    184\.2  B=10000 :   3048/   3066\.1  B=100000:   3877/   3871\.0"),
      (R19, r"integer classes \(b=1\): \[\(2, 1, '1'\), \(3, 2, '-7'\), \(11, 7, '-91'\)\]"),
      (R19, r"classes with b <= 1000, n=269\): mean span percentile = 0\.496 ± 0\.017"),
      (R19, r"observed 38 vs null 37\.2"),
      (R19, r"D>0 total 2\.41 \(K>=12: 1\.280\);  D<0 total 0\.92 ")], []),
]

# constants of the abstract
ABSTRACT_STRINGS = ["1.435618", "1.52885", "1.5591", "0.08501+0.12388", "2^{0.31m}", "1,5,7,11,13,295,1201", "$41$", "$100$"]


def main():
    bad = 0
    for label, paper_strings, transcript_tests, equalities in ROWS:
        problems = []
        for s in paper_strings:
            if s not in PAPER:
                problems.append(f"not in the paper: {s!r}")
        for rel, pattern in transcript_tests:
            text = (C / rel).read_text(encoding="utf-8")
            if not re.search(pattern, text, flags=re.M):
                problems.append(f"not in {rel}: /{pattern}/")
        for rational, decimal in equalities:
            if Fr(rational) != Fr(decimal):
                problems.append(f"{rational} is not {decimal}")
        print(f"{'ok  ' if not problems else 'FAIL'} {label}")
        for p in problems:
            print("       " + p)
        bad += bool(problems)
    missing = [s for s in ABSTRACT_STRINGS if s not in ABSTRACT]
    print(f"{'ok  ' if not missing else 'FAIL'} the abstract {missing if missing else ''}")
    bad += bool(missing)
    if bad:
        sys.exit(f"{bad} statements differ")
    print(f"ALL {len(ROWS)} STATEMENTS MATCH")


if __name__ == "__main__":
    main()
