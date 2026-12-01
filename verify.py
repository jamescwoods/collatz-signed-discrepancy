#!/usr/bin/env python3
"""Unified verifier for the certificates behind

    Collatz cycles of small discrepancy span: an order theorem, classifications at every
    period for 3x+-1, 5x+1 and 7x+1, and cycles made of periodic pieces.

Usage (from any directory, Python 3.11+, without -O):

    python3 verify.py              the default checks
    python3 verify.py --full       all checks: adds the long continued-fraction tables and the
                                   regeneration of the block-price tables
    python3 verify.py --list       list the checks and what each one supports
    python3 verify.py --only r15   run the checks whose label contains the given text
    python3 verify.py --jobs 2     run two checks at a time
    python3 verify.py --audit      afterwards run the independent audit programs (audit/run_audit.py)

A check runs one certificate program from certificates/.  It passes if the program exits with
status zero and its standard output agrees with the reference transcript recorded in the audited
archive (equal to it, or, for the short modes of three drivers, a subset of its lines, as in the
archives' own runners).  For Round 19 the references are the results file as supplied, whose
timing field is ignored, and the transcript of the certificate of Corollary 1.10.  SHA256SUMS is
checked before and after the run.  Requirements: Python
packages mpmath, sympy and numpy; g++ with C++17; for the continued-fraction tables GMP (with
gmpxx) and MPFR.  No network access is used.  Statement numbers refer to paper.pdf.

Roles of the checks of Rounds 7 to 11:  C  cycle machinery and results;  L  logarithmic forms of
those rounds, which the paper replaces by the companion paper (they are run because the archive
is carried over whole);  E  conditional energy estimates, not used by the paper.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
CERT = ROOT / "certificates"
PY = sys.executable
CXX = os.environ.get("CXX", "g++")
ENV = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1", "PYTHONHASHSEED": "0",
       "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
ENV.pop("PYTHONOPTIMIZE", None)

D, F = "default", "full"

# Rounds 7 to 11: program certificates/<key>.py, run in its own directory; its output must equal
# certificates/<key>.out.  (key, role, level, what)
ROUNDS_7_11 = [
    ("round7/asym7", "C", D, "Exact discrete entropy and nonintegral height exponents"),
    ("round7/asym_fiber7", "C", D, "Exact fractional-height fiber audit on the true model z=2^(-1/M) and adversarial integer perturbations"),
    ("round7/binomial7", "C", D, "A trimmed finite-interval binary mask whose three-level mark entropy exceeds Bin(7,1/2)"),
    ("round7/cf7", "C", D, "A finite certificate through periods of 2^262144"),
    ("round7/controls7", "C", D, "Control corpus and external-input audit"),
    ("round7/effective7", "C", D, "Explicit large-period bounds at all thirteen levels"),
    ("round7/effective_pade7", "C", D, "Optional stronger all-period bounds from the finite Padé height input"),
    ("round7/g2_audit", "C", D, "A twelve-term order-six kernel with spectral cost tending to twelve"),
    ("round7/g2_bound7", "C", D, "A six-difference, 12-monomial block"),
    ("round7/interp7", "C", D, "Independent partial-rank-fiber and finite-slab audits on exact perturbed curves"),
    ("round7/pade7", "L", D, "An independent explicit bound for the homogeneous two-logarithm form"),
    ("round7/pade_audit7", "L", D, "Independent audit of the explicit homogeneous logarithm estimate"),
    ("round7/pade_uniform7", "L", D, "A scale-free effective homogeneous bound"),
    ("round7/peel7", "C", D, "Hierarchical reconstruction from a rank-ordered rational cycle"),
    ("round7/quarter7", "C", D, "An all-period 5/4 exclusion using Rhin only"),
    ("round7/small_cycles", "C", D, "Finite short-cycle certificate"),
    ("round7/thirteen_tenths", "C", D, "An all-period unrestricted exclusion at 13/10"),
    ("round7/variance7", "C", D, "Entropy of integer signed marks on a finite interval"),
    ("round8/data8", "C", D, "Arbitrary-gcd regression examples"),
    ("round8/den8", "C", D, "Full-period rational denominator with unrestricted gcd"),
    ("round8/denheight8", "C", D, "Full-period denominator exponent by lifting the highest shift into time"),
    ("round8/entropy8", "C", D, "Exact upper-width bonus using the effective homogeneous height cap 8.79"),
    ("round8/height_affine8", "C", D, "Endpoint-only rational audit of every continuous intermediate height, no mesh"),
    ("round8/height_slab8", "C", D, "Reduced-period entropy certificate at span 4/3"),
    ("round8/lap8", "C", D, "Period reduction and the order of the denominator multiplier"),
    ("round8/lift_entropy8", "C", D, "Recovering the lap in the last signed difference"),
    ("round8/pade8", "L", D, "An explicitly effective homogeneous two-logarithm estimate"),
    ("round8/pade8_audit", "L", D, "Independent stationary-point and explicit integration-coefficient audit"),
    ("round8/stronger_width8", "C", D, "Optional unconditional refinement of the 4/3 entropy certificate to 3343/2500"),
    ("round8/temporal8", "C", D, "Full-period terminal stencils"),
    ("round9/aux9", "L", D, "A uniform effective homogeneous logarithmic form"),
    ("round9/auxall9", "L", D, "Complete the homogeneous linear form down to m=1 with the regenerated CF rows"),
    ("round9/auxrank9", "C", D, "Mixed small and returning spacings in a partial slab"),
    ("round9/auxsharp9", "L", D, "Refined short symmetric integral constants, using the supplementary psi sieve"),
    ("round9/energy9", "C", D, "Individual signed-level distributions and pure sums"),
    ("round9/energy9_basis", "C", D, "A basis of the rank/time lattice recovers a fraction of the full lap entropy"),
    ("round9/energy9_controls", "C", D, "Exact stress tests for the sumset and individual-level entropy calculations"),
    ("round9/energy9_dilations", "C", D, "A dilation distribution that attains the spectral floor"),
    ("round9/entropy9", "C", D, "Combining two eligible times without a hypothesis on the mask"),
    ("round9/geometry9", "C", D, "A short time shift for the highest difference"),
    ("round9/headline9", "C", D, "Strict margins for the two BLS conclusions"),
    ("round9/lucas9", "L", D, "An exact Lucas cancellation in the stronger symmetric integral"),
    ("round9/mixed9", "C", D, "A cubic Vandermonde with two different rank scales"),
    ("round9/pairslab9", "C", D, "Effective two-time upper bound on the 5.132 height cap"),
    ("round9/prime9", "L", D, "A genuine uniform prime deletion in the original six-factor integral"),
    ("round9/psi9", "L", D, "LCM bound at the effective onset"),
    ("round9/slab9", "C", D, "All-period integer certificate with the symmetric-integral height cap"),
    ("round9/stencil_factor9", "C", D, "The leading moment form of an ideal planar stencil"),
    ("round9/stencil_floor9", "C", D, "A two-scale refinement of the Newton stencil floor"),
    ("round9/symmetric_audit9", "L", D, "Stationary points, rational primitives and quadrature"),
    ("round9/tables9", "C", D, "Regenerate all 558 individual rows and 102 CF bands, with exact integer margins"),
    ("round10/classify10", "C", D, "Exhaust all possible cycle minima after applying the effective period and height caps"),
    ("round10/controls10", "C", D, "Exact Syracuse controls"),
    ("round10/den10", "C", D, "Effective temporal-lift denominator inequality"),
    ("round10/energy_aux10", "E", D, "Finite falsification tests for the fixed-denominator Track A lemmas"),
    ("round10/energy_counts", "E", D, "Counting near-equal exponential pair sums"),
    ("round10/hybrid10", "E", D, "Conditional paired-energy implications"),
    ("round10/local10", "E", D, "Separation on consecutive temporal ranks of an exceptional mesh"),
    ("round10/period10", "C", D, "Effective small-denominator periods and exhaustive classifications"),
    ("round10/prime10", "L", D, "Symmetric integral: exact prime-power deletion and effective log-form refinement"),
    ("round10/sparse10", "C", D, "An all-period entropy budget and an exact binary partition function"),
    ("round10/trade10", "C", D, "Density versus span for arbitrary defect positions"),
    ("round11/auditfive11", "C", D, "Independent brute checks of the arithmetic cutoffs and 5-adic residues"),
    ("round11/cfbridge11", "C", F, "The finite bridge in the classical cycle application"),
    ("round11/controls11", "C", D, "Exact algebraic-field checks for the span-free identities and controls"),
    ("round11/cross11", "C", D, "Final mean-discrepancy and rational-denominator constants"),
    ("round11/fivecycle11", "C", D, "Positive integer cycles of 5x+1"),
    ("round11/inhom11", "L", D, "All-height inhomogeneous three-logarithm comparison with a freely chosen integral sign"),
    ("round11/inhom5sharp11", "L", D, "Second rational weight certificate for the four-number form"),
    ("round11/inhomfive11", "L", D, "Effective logarithmic forms in 1, ln 2, ln 3, ln 5"),
    ("round11/logfive11", "L", D, "An effective homogeneous two-logarithm bound for 2 and 5"),
    ("round11/loglll11", "L", D, "Third auxiliary profile including cubic and quintic factors"),
    ("round11/logplus11", "L", D, "Second elementary-degree auxiliary profile"),
    ("round11/logpref11", "L", D, "Removing the prefactor loss in the homogeneous theorem"),
    ("round11/logthree11", "L", D, "Effective homogeneous form using ten symmetric factors"),
    ("round11/mean11", "C", D, "A mean discrepancy theorem without a span hypothesis"),
    ("round11/payoff11", "C", D, "Cycle consequences of the eleven-round log form"),
    ("round11/potential11", "C", D, "Mean-height rational denominator bounds and the squared excess"),
    ("round11/psi11", "L", D, "Prime estimates used in the integral certificates"),
    ("round11/psitail11", "L", D, "Small prefactors for log lcm(1,...,n)"),
    ("round11/runs11", "C", D, "An all-period two-cycle classification with growing numbers of intervals"),
    ("round11/tailprefix11", "L", D, "Tail-only Chebyshev linearizations remove the remaining global-intercept loss"),
    ("round11/transfer11", "C", D, "Legal excesses of unbounded height"),
    ("round11/variation11", "C", D, "Centered total variation without a span bound"),
]

ROLE = {"C": "cycles", "L": "logarithmic form, replaced by the companion paper", "E": "energy estimate, not used"}


def T(label, level, rnd, prog, args, transcript, what, mode="equal"):
    """Python driver run from the root of its round.  mode: equal (output equals the transcript),
    subset (every output line occurs in the transcript), concat (output equals the listed files
    in order), status (exit status only; the driver compares with its own stored tables), timed
    (equal after a running time printed as "(12s)" is masked)."""
    return dict(label=label, level=level, kind="driver", rnd=rnd, prog=prog, args=list(args),
                transcript=transcript, what=what, mode=mode)


def C(label, level, rnd, src, args, transcript, what):
    """C++ continued-fraction program: compiled in a temporary directory, output must equal the transcript."""
    return dict(label=label, level=level, kind="cf", rnd=rnd, prog=src, args=list(args),
                transcript=transcript, what=what, mode="equal")


CHECKS = [
    dict(label=f"r{key.split('/')[0][5:]}/{key.split('/')[1]}", level=level, kind="pair", rnd=int(key.split("/")[0][5:]),
         prog=key.split("/")[1] + ".py", args=[], transcript=key.split("/")[1] + ".out",
         what=f"{what} [{ROLE[role]}]", mode="equal", role=role)
    for key, role, level, what in ROUNDS_7_11
] + [
    # ---------------------------------------------------------------- Round 12: telescoping dilation, 5x+1, three-time code
    T("r12/five-endpoints", D, 12, "pay/peel12.py", [], "pay/peel12.out",
      "Proposition 2.3 and Theorem 1.3 (earlier widths 1.520 and 1.525): stencil masses, prices, margins"),
    T("r12/classical-three-time", D, 12, "pay/pay_three.py", [], "pay/pay_three.out",
      "Theorem 1.2 (earlier width 1.4300): the three-time code, twelve margins"),
    T("r12/five-sparse", D, 12, "pay/sparse12.py", [], "pay/sparse12.out",
      "Theorems 1.6 and 1.8 for 5x+1 (earlier constants): sparse and mean tests in the tail"),
    T("r12/stencil-controls", D, 12, "pay/audit_peel.py", [], "pay/audit_peel.out",
      "Proposition 2.3: exact expansion of the fourteen stencils and of the telescoping bound"),
    C("r12/five-long-bands", F, 12, "pay/bridge5.cpp", ["262144", "4194304"], "pay/bridge5.out",
      "Theorem 1.3 (finite periods): continued-fraction bands for log_2 5 from 2^262144 to 2^4194304"),
    # ---------------------------------------------------------------- Round 13: the classical finite bridge at width 1.44
    T("r13/finite-height", D, 13, "payoff/finite_height.py", [], "payoff/finite_height.out",
      "Round 13 height constants (replaced by the companion paper)"),
    T("r13/classical-finite-width", D, 13, "payoff/small_width.py", [], "payoff/small_width.out",
      "Theorem 1.2 (finite periods): width 1.44 on the 558 rows and the bands through 2^(2^25)"),
    T("r13/classical-tail", D, 13, "payoff/tail_costs.py", [], "payoff/tail_costs.out",
      "Theorem 1.2 (earlier width 1.43536): the twelve tail margins"),
    T("r13/height-mesh", F, 13, "payoff/height_mesh.py", [], "payoff/height_mesh.out",
      "Round 13 prime-cost mesh (replaced by the companion paper)"),
    C("r13/bridge-ratio", F, 13, "inherited/bridge.cpp", ["3", "ratio", "33554432"], "inherited/bridge_3_ratio.out",
      "Round 13 bridge for log_2 3 to 2^(2^25) (also in the companion paper)"),
    C("r13/bridge-natural", F, 13, "inherited/bridge.cpp", ["3", "natural", "16777216"], "inherited/bridge_3_natural.out",
      "Round 13 bridge for ln 3 to 2^(2^24) (also in the companion paper)"),
    # ---------------------------------------------------------------- Round 14: 3x+1 and 5x+1, final widths
    T("r14/cycles-buffered", D, 14, "collatz/verify.py", [], "collatz/transcript.txt",
      "Theorems 1.2, 1.3, 1.6, 1.8: widths 1.43555 and 1.52865, mean excess, 5x+1 densities (stored price vectors)",
      mode="subset"),
    T("r14/cycles-sharp", D, 14, "collatz/verify.py", ["--sharp"], "collatz/transcript.txt",
      "Theorems 1.2 and 1.3: widths 1.435618 (369 bits) and 1.52885 (143 bits) (stored price vectors)", mode="subset"),
    T("r14/cycles-full", F, 14, "collatz/verify.py", ["--full"], "collatz/transcript.txt",
      "Theorems 1.2, 1.3, 1.6, 1.8: the same with every price vector regenerated"),
    T("r14/finite-replay", D, 14, "collatz/low_period/replay.py", [], "collatz/low_period/replay.out",
      "Theorems 1.2 and 1.3 (finite periods): tiny and intermediate periods for 3x+1 and 5x+1, capped replays"),
    T("r14/finite-replay-cf", F, 14, "collatz/low_period/replay.py", ["--full-cf"], "collatz/low_period/full_transcript.txt",
      "Theorems 1.2 and 1.3 (finite periods): the same with both long continued-fraction tables regenerated"),
    # ---------------------------------------------------------------- Round 15: 3x-1, and the finite part for 7x+1
    T("r15/signed-finite", D, 15, "signed/verify.py", [], ["signed/minimum.out", "signed/finite.out", "signed/controls.out"],
      "Theorem 1.2 for 3x-1 (finite periods): minima through 1.5e9, 107 rows, 114 bands, controls", mode="concat"),
    T("r15/signed-finite-cf", F, 15, "signed/verify.py", ["--cf"], None,
      "Theorem 1.2 for 3x-1 (finite periods): the same with all 114 continued-fraction rows regenerated", mode="status"),
    T("r15/signed-bands-python", F, 15, "signed/bridge_python.py", ["--all"], None,
      "Theorem 1.2 for 3x-1: the twelve long bands by a second program without a compiler", mode="status"),
    T("r15/signed-tail", D, 15, "signedtail/verify_tail.py", [], "signedtail/run.txt",
      "Theorems 1.2, 1.6, 1.8 for 3x-1: tail margins, mean excess, densities 0.0687 and 0.06745", mode="subset"),
    T("r15/signed-tail-prices", F, 15, "signedtail/verify_tail.py", ["--prices"], "signedtail/run.txt",
      "Theorem 1.2 for 3x-1: the same with the price vectors regenerated (369 and 15,595 bits)"),
    T("r15/seven-first", D, 15, "sevencycles/check7.py", [], "sevencycles/result.txt",
      "Theorem 1.4 (finite periods; earlier width 1.182): candidates, replays, bands, controls"),
    T("r15/seven-first-full", F, 15, "sevencycles/check7.py", ["--full"], None,
      "Theorem 1.4 (earlier width 1.182): continued-fraction tables and price tables regenerated", mode="status"),
    # ---------------------------------------------------------------- Round 16: 7x+1, final widths
    T("r16/seven", D, 16, "cycles/check16.py", [], "cycles/verification.txt",
      "Theorems 1.4, 1.6, 1.8 for 7x+1: widths 1.55 to 1.5591, densities, mean excess (stored price tables)", mode="subset"),
    T("r16/seven-full", F, 16, "cycles/check16.py", ["--full"], "cycles/verification.txt",
      "Theorem 1.4: the same with the four price tables regenerated"),
    T("r16/seven-finite", F, 16, "cycles/finite.py", [], "cycles/finite_replay.txt",
      "Theorem 1.4 (finite periods): span at most 2 below 2^(2^24): 31 rows, 40 capped replays, 50 long bands"),
    # ---------------------------------------------------------------- Round 19: periodic pieces; census
    T("r19/tests", D, 19, "collatz_round19_tests.py", ["30", "60"], "collatz_round19_results.txt",
      "Sections 7 and 8: the Round 19 tests as supplied: block identity, the two congruences, the piece bound on random "
      "rational cycles, two-piece words, the census of 20,528,530 rational cycles (needs about 1 GB of memory)", mode="timed"),
    T("r19/corollary", D, 19, "corollary19.py", [], "corollary19.out",
      "Corollary 1.10 and Table 5: no positive cycle of at most 41 periodic pieces (42 and 43 with M_0 = 1.375e11); no "
      "cycle of either sign of at most 8 (or 9) pieces without external input; by rational arithmetic"),
]


# --------------------------------------------------------------------------- helpers

def norm(text):
    return "\n".join(line.rstrip() for line in text.replace("\r\n", "\n").strip().split("\n"))


def rnd_dir(rnd):
    return CERT / f"round{rnd}"


def build_cf(source, exe):
    """Compile a continued-fraction program.  The sources detect <mpfr.h> themselves."""
    flags = [CXX, "-O3", "-std=c++17", str(source), "-o", str(exe)]
    out = ""
    for libs in (["-lgmpxx", "-lgmp", "-lmpfr"], ["-lgmpxx", "-l:libmpfr.so.6", "-lgmp"], ["-lgmpxx", "-lgmp", "-l:libmpfr.so.6"]):
        r = subprocess.run(flags + libs, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode == 0:
            return True, ""
        out = r.stdout
    return False, out


def run_cmd(cmd, cwd):
    r = subprocess.run([str(c) for c in cmd], cwd=cwd, env=ENV, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return r.returncode, r.stdout, r.stderr


def run_check(c):
    base = rnd_dir(c["rnd"])
    if c["kind"] == "pair":
        code, out, err = run_cmd([PY, "-B", c["prog"]], base)
        ref = [base / c["transcript"]]
    elif c["kind"] == "cf":
        with TemporaryDirectory(prefix="cf-") as tmp:
            exe = Path(tmp) / "bridge"
            built, msg = build_cf(base / c["prog"], exe)
            if not built:
                return False, msg + "\n[the program could not be built: it needs g++, GMP with gmpxx, and MPFR]"
            code, out, err = run_cmd([exe, *c["args"]], base)
        ref = [base / c["transcript"]]
    else:
        code, out, err = run_cmd([PY, "-B", c["prog"], *c["args"]], base)
        t = c["transcript"]
        ref = [] if t is None else [base / x for x in (t if isinstance(t, list) else [t])]
    if code:
        return False, out[-3000:] + err[-3000:] + f"\n[exit status {code}]"
    got = norm(out)
    if c["mode"] == "status":
        return True, out
    want = norm("\n".join(p.read_text(encoding="utf-8").strip("\n") for p in ref))
    if c["mode"] == "timed":
        got, want = (re.sub(r"\(\d+s\)", "(Ts)", s) for s in (got, want))
    if c["mode"] == "subset":
        lines = set(want.split("\n"))
        missing = [line for line in got.split("\n") if line not in lines]
        if missing or not got:
            return False, out[-6000:] + f"\n[{len(missing)} output lines are not in {c['transcript']}; first: {missing[:1]}]"
    elif got != want:
        return False, out[-6000:] + f"\n[output differs from {c['transcript']}]"
    return True, out


def manifest_check(tag):
    lines = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA256 mismatch for {name} ({tag})")
    print(f"SHA256SUMS: {len(lines)} files verified ({tag})", flush=True)


def describe(c):
    if c["kind"] == "pair":
        return f"round{c['rnd']}/{c['prog']}"
    return f"round{c['rnd']}/{c['prog']} {' '.join(c['args'])}".rstrip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true", help="also run the long checks")
    ap.add_argument("--list", action="store_true", help="list the checks and exit")
    ap.add_argument("--only", metavar="TEXT", action="append", help="run only the checks whose label contains TEXT (repeatable)")
    ap.add_argument("--jobs", type=int, default=1, help="number of checks run at the same time (default 1)")
    ap.add_argument("--verbose", action="store_true", help="print the full output of every check")
    ap.add_argument("--no-manifest", action="store_true", help="skip the SHA256SUMS check (for development)")
    ap.add_argument("--audit", action="store_true", help="afterwards run the independent audit programs in audit/")
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit("run without -O: the certificate programs use assertions")
    if opts.jobs < 1:
        ap.error("--jobs must be positive")
    if opts.list:
        for c in CHECKS:
            print(f"{c['label']:26s} [{c['level']:7s}] {describe(c)}\n{'':26s} {c['what']}")
        return
    selected = [c for c in CHECKS if (opts.full or c["level"] == D)
                and (not opts.only or any(t in c["label"] for t in opts.only))]
    if not selected:
        ap.error("no check selected")
    if not opts.no_manifest:
        manifest_check("before")
    failed = []
    start = time.time()

    def job(c):
        t0 = time.time()
        try:
            ok, out = run_check(c)
        except Exception as exc:  # a missing tool, for example
            ok, out = False, f"{type(exc).__name__}: {exc}"
        return c, ok, out, time.time() - t0

    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        for fut in as_completed([pool.submit(job, c) for c in selected]):
            c, ok, out, dt = fut.result()
            print(f"{'PASS' if ok else 'FAIL'}  {c['label']:26s} {dt:8.1f} s   {c['what']}", flush=True)
            if opts.verbose or not ok:
                print(out[-6000:], flush=True)
            if not ok:
                failed.append(c["label"])
    if not opts.no_manifest:
        manifest_check("after")
    if failed:
        raise SystemExit(f"FAILED: {sorted(failed)}")
    mode = "full" if opts.full else "default"
    print(f"All {len(selected)} checks passed ({mode} mode, {time.time() - start:.0f} s).", flush=True)
    if opts.audit:
        raise SystemExit(subprocess.run([PY, str(ROOT / "audit" / "run_audit.py")], env=ENV).returncode)


if __name__ == "__main__":
    main()
