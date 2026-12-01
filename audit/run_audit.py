#!/usr/bin/env python3
"""Run the independent audit programs.

    python3 audit/run_audit.py            the quick set: the programs behind the statements of the paper
    python3 audit/run_audit.py --all      also the long programs, and those for notes of roles L and E
    python3 audit/run_audit.py --set L    one set only (quick, long, L or E; may be repeated)
    python3 audit/run_audit.py --list     list the programs and what each one recomputes
    python3 audit/run_audit.py --only r14 run the programs whose name contains the given text

The audit programs were written by the auditing system separately from the certificate programs.
They read files under certificates/ as data only and never import from them.  A program passes
here if it exits with status zero and its output contains the strings listed for it, which are
values that the audit reported.  The programs of the round directories are run in a temporary
copy of this directory, because a few of them write scratch files, and the C++ helpers are built
there.

Sets:  quick  statements of the paper, a few minutes each at most;
       long   the same kind, but slower;
       L      checks of the logarithmic forms derived in the notes of role L, which the paper
              replaces by the bounds of the companion paper;
       E      checks of the conditional estimates of the notes of role E.
audit/README.md names the one program that this runner does not start.  Needs mpmath, sympy, numpy,
python-flint and g++ with GMP.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
CERT = HERE.parent / "certificates"
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONHASHSEED": "0", "OPENBLAS_NUM_THREADS": "1"}
ENV.pop("PYTHONOPTIMIZE", None)
CXX = os.environ.get("CXX", "g++")

# C++ helpers: name -> (source, libraries)
HELPERS = {
    "five_dp": ("round12/my_five_dp.cpp", ["-lgmpxx", "-lgmp"]),
    "q_dp2": ("round16/my_q_dp2.cpp", ["-lgmpxx", "-lgmp"]),
}
CF7 = "{C}/round7/cf7.out"
T9 = "{C}/round9/tables9.out"

# (set, directory, program, arguments, strings that must occur in the output, what is recomputed)
JOBS = [
    ("quick", ".", "imports.py", [], ["ALL 16 OLDER BOUNDS ARE IMPLIED BY THE IMPORTED BOUNDS"],
     "Section 2.2: each logarithmic bound used in the notes is implied by the three imported bounds"),
    ("quick", ".", "controls.py", [], ["ALL ENTRIES MATCH"],
     "Tables 1 and 3, the comparison cycles and the control 11/7, from the definitions"),
    ("quick", ".", "statement_constants.py", [], ["ALL 26 STATEMENTS MATCH"],
     "the numerical statements of the paper against the reference transcripts"),
    ("quick", "round7", "caps.py", [], ["0.332702 at r=10"],
     "Section 2.4: entropy ceilings and what a uniform cost could reach"),
    ("quick", "round7", "g2.py", [], ["12(D+11)/(D-6) = 12.006227"],
     "Section 2.4: the order-six stencil and its second moment"),
    ("quick", "round7", "g2b.py", [], ["D= 32768  max of (A-C) = 1"],
     "Section 2.4: the order-six second moment at every frequency"),
    ("quick", "round7", "margins.py", [], ["smallest margin -4946 bits"],
     "Section 2.6: the two tail tables of Round 7 and their sensitivity"),
    ("quick", "round7", "peel.py", [], ["1332 stencil/noise cases, every level m <= r-1 strictly monotone"],
     "Section 2.4: the peeling inequalities under adversarial errors"),
    ("quick", "round7", "sens.py", [], ["P <= 5.126562"],
     "Section 2.6: how large the height exponent may be"),
    ("quick", "round8", "order.py", [], ["control 11/7: start 11/7, b=7, g=2, order 2"],
     "Theorem 1.1: the order theorem by brute force on rational cycles"),
    ("quick", "round8", "factor6.py", [], ["inequality (6) on 404 factor ensembles"],
     "Lemma 2.2 and the factor count on rational cycles with gcd above 1"),
    ("quick", "round8", "tail8.py", [CF7], ["finite range: all 108 slabs satisfy"],
     "Round 8: the nine tail rows and the 108 slabs at every gcd"),
    ("quick", "round9", "bridge.py", [CF7], ["largest beta the bands carry: 0.45107"],
     "Section 2.6: m < 2^14, the 558 slopes and the 102 bands"),
    ("quick", "round9", "globalerr.py", [], ["global mixed-cubic checks: 166857"],
     "Section 2.4: the error of the mixed cubic on rational cycles"),
    ("quick", "round9", "pairs.py", [], ["beta 0.4275: min margin -57 bits"],
     "Section 2.5: the pair discounts and the ten tail rows of Round 9"),
    ("quick", "round9", "returns.py", [], ["max laps/gcd(b,P) = 1.000 (<= 1)"],
     "Remark 4.1: the lattice of rank returns on 400 rational cycles"),
    ("quick", "round9", "slack.py", [], ["largest beta: with pairs 0.427474, without 0.426293"],
     "Round 9: the slack of the headline width"),
    ("quick", "round10", "budget.py", [CF7], ["rate ceiling theta/5.132 = 0.308839"],
     "Section 6: the information budget 0.3086 at every period"),
    ("quick", "round10", "cycles.py", [], ["3x+5 cycle through 347: M = 17, K = 27, span = 56/17"],
     "Theorem 1.5: exhaustive search for cycles of 3n+b with no period cap"),
    ("quick", "round10", "den.py", [], ["gamma < 2: True"],
     "Remark 4.1: the denominator certificate by enumeration of vertices"),
    ("quick", "round10", "e2e.py", [], ["total 3840"],
     "Section 6: the defect-counting chain on rational cycles, with controls"),
    ("quick", "round10", "hier.py", [], ["these knobs still exclude: 0.073"],
     "Theorem 1.8: the rows for narrow spans"),
    ("quick", "round10", "period.py", [CF7], ["one-level surplus 96390 bits, two-level surplus 10497 bits"],
     "Theorem 1.5: period ceilings and numerator caps"),
    ("quick", "round10", "period2.py", [CF7], ["m = 15601: k = 24727, cap = 22201"],
     "Theorem 1.5: the bound M <= 15601 for denominators up to 1201"),
    ("quick", "round10", "sparse.py", [], ["ternary: c_b = 0.321928", "cost at alpha = .0654: 0.307765"],
     "Theorem 1.8 and Section 6: partition functions, the boundary inequality, the charge log2(5/4)"),
    ("quick", "round10", "words.py", [], ["d = 1201: [(1201, 1), (1339, 7)]  matches page 1: True"],
     "Theorem 1.5: a second completeness check by enumeration of words"),
    ("quick", "round11", "budget11.py", [T9], ["surviving reduced slopes in [2^14, 2^20): 558 (claimed 558)",
                                                "intercept 26.2, slope 16.9"],
     "Theorem 1.6 (1): the information budget in all three ranges of periods and the bootstrap"),
    ("quick", "round11", "den_check.py", [], ["onset: 1.35957*32*J_R < 2^146: True"],
     "Remark 4.1: the denominator rows of Round 11"),
    ("quick", "round11", "five_cycles.py", [], ["same set as the sweep: True"],
     "Section 3.3: the finite certificate for 5x+1 below 2^128 by a separate method"),
    ("quick", "round11", "five_rest.py", [], ["Appendix N at j=262144"],
     "Section 3.3: brute force, bands, small periods and tails for 5x+1 in Round 11"),
    ("quick", "round11", "payoff_check.py", [], ["mine  : [10838455, 9186363, 17734543"],
     "Round 11: the integer span rows with the audit's tail implementation"),
    ("quick", "round11", "track11a.py", [], ["= 0.307918 (claimed < .307918) < .3086"],
     "Proposition 1.7: the countermodel, and the cost per position"),
    ("quick", "round11", "transfer_check.py", [], ["capped transfer dominates brute force: True"],
     "Theorem 1.6 (1): floating-point cross-check of the pressure 0.100970 and of the seam (not a certificate)"),
    ("quick", "round12", "r12_pay.py", [], ["largest beta on a 1e-4 grid with positive margin: 0.5250"],
     "Proposition 2.3 and Round 12: dilated stencils and the grouped price for 5x+1"),
    ("quick", "round13", "span13.py", [], ["three-time geometry verified on 232 actual rotations"],
     "Round 13: the slab arithmetic at width 1.43536"),
    ("quick", "round13", "band13.py", ["{C}/round13", "{A}/logs/round11/bridge11.out"],
     ["12 bands, all identical to the rows of my own Round 11 bridge", "smallest slack 43029 bits"],
     "Section 3.1: the finite bands at width 1.44"),
    ("quick", "round14", "r14_classical.py", [], ["without the complete-block join (768 with the 5L charge): -3469 bits"],
     "Theorem 1.2: the four-time grouped code, the surpluses and their sensitivity"),
    ("quick", "round14", "r14_sparse.py", [], ["largest alpha3 with a positive tail at p < 15.518737: 0.018231"],
     "Theorems 1.6 (2) and 1.8: budgets for 5x+1"),
    ("quick", "round14", "r14_five.py", ["{five_dp}", "{C}/round14/collatz/block_prices.json"],
     ["no join at .52885/4096: -20766 bits"],
     "Theorem 1.3: block prices with the audit's dynamic program, and the cover of heights"),
    ("quick", "round15", "r15_signed.py", ["{C}/round15"], ["S6: (A, L) = (8501/100000, 3097/25000)"],
     "Theorems 1.2 and 1.6 for negative cycles: the finite certificate and the tail constants"),
    ("quick", "round15", "r15_seven2.py", [], ["largest surviving period 571 (claimed 571)"],
     "Section 3.4: the finite certificate for 7x+1 and the constants for sparse defects"),
    ("quick", "round16", "r16_sparse.py", [], ["marks 0..3: best alpha = 0.00929207873 at t = 1/195 (claimed .00929206 at 1/195)",
                                               "A = (r - c)/(1.00136 a) = 0.0138681718, B = r/(1.00136 a) = 0.017235615"],
     "Theorems 1.6 (3) and 1.8 for 7x+1: Span < 4 and the mean excess"),
    ("quick", "round19", "clamp.py", [], ["ALL CHECKS OF SECTION 7 PASSED", "periods with at most 100 halvings: r = 41"],
     "Section 7: Lemmas 7.1 and 7.2, Theorem 1.9, Corollary 1.10, the two-piece condition"),
    ("quick", "round19", "census.py", [], ["20,528,530 rotation classes in 139 pairs", "mean span percentile 0.496 +- 0.017",
                                            "observed 38, expected 37.2", "D > 0: 2.41 (K >= 12: 1.280)"],
     "Section 8: the census, by enumeration of all 341,905,762 words"),
    ("long", "round16", "r16_cycles.py", ["{C}/round16", "{q_dp2}"],
     ["width 15591/10000, block 4096, cap 33.366: my margin 2107 bits (claimed 2107); my 127 block prices identical to the "
      "stored table: True (0 differ); without the two-active table: margin -1559 bits",
      "width 1559/1000, block 2048, cap 33.366: my margin 22959 bits (claimed 22959)"],
     "Theorem 1.4: stencil statistics, block prices and the cover of heights for 7x+1"),
    ("long", "round7", "blocks.py", [], ["ordinary t=5 D=7: sup = 800.3333  claimed 800.3333",
                                        "signed t=2 D=9, cell 90      worst ratio 0.3600"],
     "Section 2.4: second moments of the block families at every frequency"),
    ("long", "round7", "cf.py", [CF7], ["theta computed two ways agrees to 2^-526000",
                                             "108 slabs: 0 mismatches with the archive's (qbits, ell) or failed inequalities"],
     "Section 2.6: the 108 continued-fraction slabs with a separate logarithm and Euclidean loop"),
    ("long", "round11", "bridge11.py", ["33554432", "-", "{C}/round11/cfbridge11.out"],
     ["22674816 33554432 33554722 42474150 4410900 | matches recorded row: True", "top matrix valid on both endpoints: True",
      "contiguous slabs 262144 -> 33554432"],
     "Section 2.6: the continued-fraction bridge for log2 3 to 2^(2^25), with a separate half-gcd and Arb"),
    ("long", "round11", "topcheck.py", [], ["top slab certificate holds in pure CPython integer arithmetic"],
     "Section 2.6: the top slab of that bridge with Python integers only (run after bridge11.py)"),
    ("long", "round15", "cfband.py", ["{C}/round16/cycles/cf_bands.txt", "{C}/round16/cycles/cf_extension.txt"],
     ["rows verified with my own witnesses: 50 of 50, contiguous from 2^2048 to 2^16777216"],
     "Section 3.4: separate witnesses for the 50 long continued-fraction rows of log2 7"),
    ("long", "round15", "my_min3m1.cpp", ["1500000000"],
     ["cycle minimum 1 ", "cycle minimum 5 ", "cycle minimum 17 ", "odd starts tested 750000000 up to 1500000000; cycle minima found 3;"],
     "Section 3.2: brute force for 3x-1, every odd start up to 1.5e9, with no sieve"),
    ("long", "round8", "lift.py", [], ["Parseval on Z/M with time steps including non-units: 96 cases"],
     "Remark 4.1: the temporal-lift argument on rational cycles"),
    ("long", "round9", "cubic.py", [], ["gamma < 3 theta - P/2 = 2.196787 hold"],
     "Round 9: the six-term energy identity and the minimax over the strips"),
    ("long", "round9", "slack2.py", [], ["largest B 0.42764, largest gamma 1.35974"],
     "Round 9: sensitivity to the exponent of the logarithmic form"),
    ("L", "round7", "pade.py", [], ["= 9.88458"], "notes of role L, Round 7: the simultaneous integral"),
    ("L", "round8", "pade8.py", [], ["7.7362325"], "notes of role L, Round 8: the six-factor estimate"),
    ("L", "round9", "bonus.py", [], ["planar PTE pairs"], "notes of role L, Round 9: prime deletion on the six-factor integral"),
    ("L", "round9", "mech.py", [], ["N != 0: 915 | N = 0: 0"], "notes of role L, Round 9: the two-case argument on convergents"),
    ("L", "round9", "psi.py", [], ["7.414221647 < 7.415"], "notes of role L, Round 9: the Chebyshev bound used"),
    ("L", "round9", "sym.py", [], ["5.131656997 < 5.132"], "notes of role L, Round 9: the symmetric three-factor integral"),
    ("L", "round10", "prime.py", [], ["for all odd d <= 61"], "notes of role L, Round 10: refinements and the deletion criterion"),
    ("L", "round11", "five11.py", [], ["limit exponent as d -> 0 for this profile: 14.55356189"],
     "notes of role L, Round 11: the forms in 2 and 5"),
    ("L", "round11", "five11b.py", [], ["all 164 exact structure tests pass"],
     "notes of role L, Round 11: exact structure of the forms in 2 and 5"),
    ("L", "round11", "prof11.py", [], ["arithmetic rate c < 0.485078106439"],
     "notes of role L, Round 11: the eleven-factor profile"),
    ("L", "round11", "prof11b.py", [], ["max(4.113628078, 4.1136280787)"],
     "notes of role L, Round 11: exact integrals and sizes for that profile"),
    ("L", "round11", "kmu.py", [], ["second pair: K=379256 mu=4.11366402046"],
     "notes of role L, Round 11: the pairs (K, mu) (run after prof11.py, whose constants it reads)"),
    ("L", "round11", "psi_check.py", [], ["d= 8100: sup in [163.1826, 163.1832]"],
     "notes of role L, Round 11: a Chebyshev table to 2^27"),
    ("E", "round10", "energy.py", [], ["m =  1000: lower 4794620  upper 4794620  EXACT"],
     "notes of role E: exact additive-energy counts"),
    ("E", "round10", "hybrid.py", [], ["eta = 1/10: integer B=.436 surplus 0.01012"],
     "notes of role E: the conditional thresholds"),
    ("E", "round10", "local.py", [], ["G'' in [0.1540, 0.1733] subset of [1/8, 1/4]"],
     "notes of role E: local estimates"),
]


def label(job):
    _, d, prog, args, _, _ = job
    shown = [a.replace("{C}", "certificates").replace("{A}", "audit") for a in args]
    return " ".join([prog if d == "." else f"{d}/{prog}"] + shown)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--set", action="append", choices=["quick", "long", "L", "E"])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--only", metavar="TEXT", action="append")
    ap.add_argument("--verbose", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit("run without -O: the audit programs use assertions")
    sets = set(opts.set) if opts.set else None
    chosen = [j for j in JOBS if (j[0] in sets if sets else (opts.all or bool(opts.only) or j[0] == "quick"))
              and (not opts.only or any(t in label(j) for t in opts.only))]
    if opts.list:
        for j in (JOBS if not (opts.only or sets) else chosen):
            print(f"[{j[0]:5s}] {label(j)}\n        {j[5]}")
        return
    failed = []
    start = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "audit"
        shutil.copytree(HERE, work, ignore=shutil.ignore_patterns("__pycache__"))
        built = {}
        for job in chosen:
            kind, d, prog, args, expect, what = job
            real = []
            ok_build = True
            for a in args:
                for name, (src, libs) in HELPERS.items():
                    if "{" + name + "}" in a:
                        if name not in built:
                            exe = Path(tmp) / name
                            r = subprocess.run([CXX, "-O2", "-std=c++17", str(HERE / src), "-o", str(exe), *libs],
                                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                            built[name] = str(exe) if r.returncode == 0 else None
                            if r.returncode:
                                print(r.stdout[-2000:])
                        ok_build = ok_build and built[name] is not None
                        a = a.replace("{" + name + "}", built[name] or "")
                real.append(a.replace("{C}", str(CERT)).replace("{A}", str(HERE)))
            t0 = time.time()
            cmd = [sys.executable, prog, *real]
            if prog.endswith(".cpp"):                       # a C++ program of the audit: build it, then run it
                exe = Path(tmp) / prog[:-4]
                r = subprocess.run([CXX, "-O2", "-std=c++17", str(HERE / d / prog), "-o", str(exe)],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                ok_build = ok_build and r.returncode == 0
                cmd = [str(exe), *real]
            if ok_build:
                # the three programs of the top level read the repository through their own path and write nothing
                r = subprocess.run(cmd, cwd=HERE if d == "." else work / d, env=ENV,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                out, rc = r.stdout, r.returncode
            else:
                out, rc = "[the C++ helper could not be built]", 1
            missing = [s for s in expect if s not in out]
            ok = rc == 0 and not missing
            print(f"{'PASS' if ok else 'FAIL'}  {label(job):58s} {time.time() - t0:7.1f} s   {what}", flush=True)
            if opts.verbose or not ok:
                print(out[-5000:])
                if rc:
                    print(f"[exit status {rc}]")
                if missing:
                    print(f"[missing expected output: {missing}]")
            if not ok:
                failed.append(label(job))
    if failed:
        raise SystemExit(f"FAILED: {failed}")
    print(f"All {len(chosen)} audit programs passed ({time.time() - start:.0f} s).")


if __name__ == "__main__":
    main()
