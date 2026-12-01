# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2) during the audits of Rounds 7 to 16 and 19, separately from the certificate programs in `certificates/`. They read files of `certificates/` as data only and import nothing from them. `AUDIT.md` in the repository root says what the audit covered and what it did not.

```
python3 audit/run_audit.py            # quick set
python3 audit/run_audit.py --all      # also the long programs and those for notes of roles L and E
python3 audit/run_audit.py --set L     # one set only: quick, long, L or E
python3 audit/run_audit.py --list     # every program with what it recomputes
python3 audit/run_audit.py --only r14 # the programs whose name contains the text
```

A program passes in the runner if it exits with status zero and prints the values that the audit reported for it. The runner works in a temporary copy of this directory and builds the C++ helpers there.

## Layout

| Path | Content |
|---|---|
| `imports.py` | each of the sixteen logarithmic bounds used in the proof notes is implied by the three bounds imported from the companion paper, on the range where it is used (Section 2.2 of the paper) |
| `controls.py` | Tables 1 and 3 of the paper, the comparison cycles and the control 11/7, recomputed from the definitions |
| `statement_constants.py` | 26 groups of numerical statements of the paper compared with the reference transcripts of the certificates |
| `make_provenance.py` | writes `PROVENANCE.tsv` from the extracted archives |
| `run_audit.py` | the runner |
| `round7/` to `round16/` | the audit programs of each round |
| `round19/` | `clamp.py` (Section 7 of the paper), `census.cpp` and `census.py` (Section 8) |
| `logs/round11/bridge11.out` | output of the audit's own continued-fraction bridge for log₂ 3 up to 2^(2^25) |

The sets of the runner: `quick` and `long` contain the programs behind statements of the paper; `L` contains the checks of the logarithmic forms derived in the proof notes of role L, which the paper replaces by the bounds of the companion paper; `E` contains the checks of the conditional estimates of the notes of role E. `python3 audit/run_audit.py --list` prints the set and the purpose of every program.

## Long programs

`--all` also starts the following.

| Program | What it does |
|---|---|
| `round11/bridge11.py` (with `myhgcd.py`) | rebuilds the continued-fraction bridge for log₂ 3 from 2^262144 to 2^(2^25) with a separate half-gcd engine and Arb enclosures, verifies every candidate exactly, and compares the rows with the certificate's table. `mpfr_log.py` writes the MPFR value of the same number for a comparison, which the runner skips. |
| `round11/topcheck.py` | rechecks the top slab of that bridge with Python integers only |
| `round15/cfband.py` (with `myhgcd.py`) | separate witnesses for the 50 long continued-fraction rows of log₂ 7 |
| `round15/my_min3m1.cpp` | brute force for 3x−1: every odd start up to 1.5·10^9 descends below itself except 1, 5 and 17 |
| `round16/r16_cycles.py` | block prices for 7x+1 with the audit's dynamic program, the cover of heights, and the effect of the two-term refinement at the four widths |
| `round7/blocks.py`, `round7/cf.py`, `round8/lift.py`, `round9/cubic.py`, `round9/slack2.py` | long checks of the first rounds |

## A program that the runner does not start

`round15/r15_tail7.py` recomputes the tail of the first 7x+1 width (1.182, Round 15), which Round 16 superseded. It is long: it did not finish within half an hour here, and it was not rerun to completion for this release; its last complete run was in the Round 15 audit. It is kept as part of the record of that audit. To run it: build `round15/my_q_dp.cpp` with `g++ -O2 -std=c++17 my_q_dp.cpp -o q_dp -lgmpxx -lgmp`, then `python3 r15_tail7.py ../../certificates/round15 ./q_dp` in `round15/`.

## Notes

- `round11/pairs9.py` is a copy of `round9/pairs.py`, kept because `round11/payoff_check.py` imports it under that name.
- `round11/kmu.py` reads constants that `round11/prof11.py` writes, so it runs after it (the runner works in a temporary copy, and `--all` keeps the order).
- `round11/five11b.py` was changed for this release in two places: the working precision of its last part was raised to 1,200 digits, and a diagnostic print that overflowed a float was repaired. The checks themselves are unchanged.
- Two helpers are compiled by the runner: `round12/my_five_dp.cpp` (block prices for 5x+1) and `round16/my_q_dp2.cpp` (block prices for 7x+1). They need GMP. `round15/my_q_dp.cpp` is the helper of `r15_tail7.py`.
- The floating-point programs (`round11/transfer_check.py` and the diagnostic parts of others) are cross-checks, not certificates; the certificates are in `certificates/` and use exact arithmetic or directed rounding.
