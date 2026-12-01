# Independent audit record

This file records what the independent audit of this work checked, what it did not check, which flags it raised, and how each flag is handled in this release. The audit was carried out by Claude Fable 5.2 (Anthropic; sessions configured as `claude-fable-5-2`), an AI system that did not produce the proofs or the certificates of Rounds 7 to 16. It is not a formal verification, and no human mathematician has checked the proofs. For Round 19 the separation is weaker; section 7 says how.

## 1. What was audited

The proofs and certificates of Sections 2 to 6 of the paper were produced by GPT-6.2 Astra (OpenAI) in ten rounds and audited round by round.

| Round | Material | SHA-256 |
|---|---|---|
| 7 | `Hierarchical_Differences_Verification.zip` | `08663d2b79dcfac7c52e6c3836cdc8c1b96bd3793de23ee86cc4cc3f1b277959` |
| 7 | `Hierarchical_Differences.pdf` | `c6519b8d7aeacc48fb05904449575b58b775dc061da90882d6c1ebf792fedb59` |
| 8 | `Full_Period_Collatz_Verification.zip` | `a571038714e1404496d664902a5d0420c1d57ac235d6b7bcfdce910bb6a8dbdb` |
| 8 | `Full_Period_Collatz_Cycles.pdf` | `2693dc11d89fb15f6abf8a6e995dd6527947865ec462ba7f1a7d686bc5e60816` |
| 9 | `Rank_Returns_and_Collatz_Verification.zip` | `b24798cf848b569443ba4e1d91f1802d4c909c4dd0a391c130ff8c7ab4673e48` |
| 9 | `Rank_Returns_and_Collatz_Cycles.pdf` | `e49fbdcc732b5d63dd586a38b9281e83f78aa8213116e944245856f02d78dac0` |
| 10 | `Periods_Defects_and_Exponential_Energy_Verification.zip` | `8ef578d2acf7a9e216afbe3a0dd305b2810158d9bdc4f9026e86a085181c4d43` |
| 10 | `Periods_Defects_and_Exponential_Energy.pdf` | `7b5266293e89a31f13d9ee868565a3b111b920b1cc1613e6191af3ce6855c10e` |
| 11 | `Round_11_Verification.zip` | `af824bf1560740650b888cde3910ab6967527d3cdb1085a47ed55ceec2f9689a` |
| 11 | `Round_11_Exponential_Discrepancy.pdf` | `696b1276bd3efb823d96af7c6f3734ade901687f88f746485d6e9ab30eb3625d` |
| 11 | `Round_11_Proof_Appendix.pdf` | `224b3e6ecf5296369a5b528625379a78f159b2049c9e8717428e6e9077a0d9c1` |
| 12 | `Round_12_Verification.zip` | `08842f44cd41a9f48ee272f9b9469b41e888116c7a82234e564479eebc951397` |
| 13 | `Round_13_Verification.zip` | `cb90b51b9a800ad2923f307f27e8c81a0503d951de629310d73fa922c318b478` |
| 13 | `Round_13_Logarithmic_Forms_and_Pi.pdf` | `09931dbc3c172dce818be60b078f865c38b69b6c62760f1e86ddf673afb4f248` |
| 13 | `Round_13_Proof_Appendix.pdf` | `5b9d97bc105aa2ed7d3a3fe3f364f4ccf1d0f1486b3330d82a89e11efacb5c74` |
| 14 | `Round_14_Verification.zip` | `99b75b9b9e7689259311550afc6fe3c8b0ee74466af387294d82ed06f9f73ac6` |
| 15 | `Round_15_Verification.zip` | `d0f7d125ff2b12383b17572184abc5b7cf6e2f9ec64efa8a319b76d02268172e` |
| 16 | `Round_16_Verification.zip` | `1b870427559da3040acd4645901d3937a92733e56f03e537090144971084d574` |
| 16 | `Round_16_Logarithmic_Forms_and_Zeta.pdf` | `7c042e0d81b3d9a16c276d6cb98af30dc2b7b4f6dfc8d55fc653335049744eb3` |
| 16 | `Round_16_Proof_Appendix.pdf` | `b4851c8300e6ac04869fd27951f11afee526cd17c4541bf36f5490d7c784cc9a` |
| 19 | `collatz_round19_tests.py` | `3723d35ef16d5829bd46c8929fad7435dc1a76a7eda8a089a6ee995866c7667d` |
| 19 | `collatz_round19_results.txt` | `3ada52bc7a1b00a860ce9ae8ad843ba1bd2551ca074e753f5f4d8f91fcd4075a` |

The archive of Round 11 contains the directories of Rounds 7 to 10 as well, identical to the archives of those rounds. Rounds 12 to 16 also contained material on logarithmic forms, π, ζ(2) and ζ(3); that material is in the companion repositories `effective-diophantine-constants` and `effective-zeta2-zeta3` and is not part of this release. The Round 19 material is by Claude Opus 5.5 (Anthropic): a memo, read in the relay and not reproduced, and the two files listed.

What each round contributed to this paper:

- Round 7: reconstruction of ranks from signed differences (peeling), the entropy of signed stencils, the first tails and the 108 continued-fraction slabs; widths 5/4 and 13/10 when gcd(K, M) = 1.
- Round 8: the order theorem (Theorem 1.1), which removes the hypothesis on the gcd; rational cycles.
- Round 9: coding of two times at once; partial slabs; the 558 individual slopes and the 102 bands.
- Round 10: denominators and 3x+d (Theorem 1.5 and Remark 4.1); the density of defects for positive 3x+1 cycles (Theorem 1.8).
- Round 11: 5x+1 at span 2 and below 2^128; the mean excess and the countermodel (Theorem 1.6 (1), Proposition 1.7); the 33.5-million-bit continued-fraction bridge.
- Round 12: dilated stencils (Proposition 2.3) and grouped prices; first 5x+1 widths above 3/2.
- Round 13: the finite range at width 1.44.
- Round 14: the final theorems for 3x+1 and 5x+1 (Theorems 1.2 for positive cycles and 1.3); complete blocks; the small periods of 5x+1.
- Round 15: negative cycles (Theorem 1.2, both signs; Theorem 1.6 for negative cycles); 7x+1 at a first width; density of defects for 5x+1 and 7x+1.
- Round 16: the final theorem for 7x+1 (Theorem 1.4); Span < 4; Theorem 1.6 (3).
- Round 19: periodic pieces (Theorem 1.9, Corollary 1.10) and the census (Section 8).

## 2. Method

For every claim of Rounds 7 to 16 the audit (a) read the proof, (b) replayed the supplied verifier on a copy after checking the archive hashes and scanning the code, and (c) recomputed the claim with separately written code, reading the supplied tables as data only. The audit programs are in `audit/`. The reports of the audits were delivered in the relay round by round; they are not reproduced here, and this file is the record for this release.

## 3. Verdicts

- **Rounds 7 to 11: pass** for the parts used here. No mathematical error was found in the results stated in the paper. Several statements of those rounds are asymptotic with an unspecified threshold; no theorem of the paper uses them (flag F-8).
- **Round 12: pass.** Every headline number reproduced.
- **Round 13: pass.**
- **Round 14: pass.** The surpluses at the two sharpest widths are thin and depend on named ingredients (flag F-2).
- **Round 15: pass** for the parts used here (flags F-3 and F-5).
- **Round 16: pass** for the parts used here, with one statement of a note corrected in the paper (flag F-1).
- **Round 19: the statements are correct;** the proofs were supplied by the audit, and the corollary was recomputed and changed (section 7).

## 4. Independent recomputation

**Rounds 7 to 11.** Entropy ceilings and the second moments of the stencils at every frequency, including the order-six kernel; the 108 continued-fraction slabs with a separate logarithm and Euclidean loop; the tail tables; the peeling inequalities under adversarial errors (1,332 cases, 400-digit arithmetic); the order theorem by brute force on rational cycles, with the controls 11/7 and 2471/295; the temporal-lift argument on rational cycles with gcd above 1; the 558 slopes and the 102 bands; the pair discounts and the ten tail rows; the lattice claims on 400 rational cycles; an exhaustive search for cycles of 3n + b with no period cap, which finds the cycles of Table 3 and the comparison cycles; the period ceilings and numerator caps of Section 4, with M ≤ 15601; the partition functions of Section 6, with the boundary inequality checked against enumeration on random small windows; the denominator certificate by enumeration of vertices; the finite certificate for 5x+1 below 2^128 by a separate method (determinant sweep, Legendre's criterion above 2^60, replay); the information budgets in all three ranges of periods. The pressure 0.100970 was cross-checked in floating point, which is not a certificate. The continued-fraction bridge to 2^(2^25) for log₂ 3 was rebuilt with a separate half-gcd engine and Arb enclosures (`audit/logs/round11/bridge11.out`).

**Rounds 12 to 16.** The surpluses of Table 2 were reproduced with separately written dynamic programs in C++ (`my_five_dp.cpp`, `my_q_dp.cpp`, `my_q_dp2.cpp`), and the 127 block prices agree in all four tables. All 750,000,000 odd starts up to 1.5·10^9 were checked for 3x−1 by brute force (`my_min3m1.cpp`); the only starts that do not descend are 1, 5 and 17. The 50 long continued-fraction rows for 7x+1 were verified with separate witnesses (`cfband.py`), and the 12 long bands for log₂ 3 agree with the rows of the Round 11 bridge of the audit. The finite certificate for 7x+1 was recomputed (31 pairs, four survivors, largest period 571). Sensitivity of the tightest surpluses: see flags F-1 and F-2.

**This release.** `audit/imports.py` certifies that each of the sixteen logarithmic bounds used in the notes is implied by the three imported bounds on the range where it is used. `audit/controls.py` recomputes Tables 1 and 3, the comparison cycles and the control 11/7 from the definitions. `audit/statement_constants.py` compares 26 groups of numerical statements of the paper with the reference transcripts.

## 5. Flags and their resolution

| Flag | Round | Resolution in this release |
|---|---|---|
| F-1. The note on 7x+1 calls the two-term refinement optional. It is needed for the width 1.5591: the audit's recomputation without it gives −1,559 bits at that width and 19,258 bits at 1.559. | 16 | The paper says so (Section 2.5), and the appendix carries a remark under the note. The note is unchanged. |
| F-2. The surplus of 369 bits at 1.435618 needs both the complete blocks (−3,469 bits with ordinary blocks) and the exponent 4.054323765 (−15,697 bits with 4.05493). The 143 bits at 1.52885 need the complete blocks (−20,766 bits without). | 14 | Stated in Sections 3.1 and 9 of the paper and in a remark of the appendix. The widths 1.43555 and 1.52865 have surpluses of 15,595 and 8,825 bits. |
| F-3. The tail of the first 7x+1 width holds with J = 2^24, as its proof says; the default 2^22 of `width_tail.py` is not sufficient, and `check7.py` sets 2^24. | 15 | That width (1.182) is superseded by Round 16 and is quoted in the paper as history only. Remark in the appendix. |
| F-4. The boundary charge of the ternary partition function is quoted as 0.323 bits. | 10 | Verified: it is −log₂(1 − 2t) at t = 1/10, that is log₂(5/4) = 0.32192…; the program prints 0.322022 as its rounded-up value. The audit rederived the inequality (1 − zt) Z_U Z_V ≤ Z_UV ≤ Z_U Z_V and tested it against enumeration at every cut of random small windows, together with the bound for a change at one position (`audit/round10/sparse.py`, which prints c_b = 0.321928; `audit/round11/transfer_check.py` for the seam of the pressure computation). Section 6 of the paper gives the exact value. |
| F-5. The margins of Theorem 1.6 are a few millionths of a bit per position. | 11, 15, 16 | By design; the comparisons are exact. Stated in Section 9. |
| F-6. A continued-fraction program for another topic in the archives of Rounds 15 and 16 (`zeta_cf.cpp`) fails to build where the MPFR header is installed, because nothing defines `HAS_MPFR_H`. | 15, 16 | That program is not part of this release. The continued-fraction programs used here test for `<mpfr.h>` with `__has_include` and need no flag; `verify.py` builds each with `-O3 -std=c++17` and links GMP and MPFR. No compile flag was missing in the cycle material. For log₂ 3 the audit also has a bridge that needs no compiler (`audit/round11/bridge11.py`, python-flint and a separate half-gcd); its log is in `audit/logs/`. |
| F-7. Two notes of role L attribute a list of polynomials to equation (7) of Bondareva, Luchin and Salikhov (2018); the list is in Section 2 of that paper, before the equation. | 9, 11 | Remarks in the appendix. The paper does not use those notes: it imports the bounds of the companion paper. |
| F-8. Several statements of Rounds 8 and 9 are asymptotic, with an unspecified threshold, and the notes of Rounds 7 to 9 quote a logarithmic bound with an unspecified threshold. | 7 to 9 | No theorem of the paper uses them; the appendix marks each such note. |
| F-9. The Round 7 note on the finite slabs describes Hercher's bound as an optional shortcut. | 7 | Not used for Theorems 1.1 to 1.8: the periods 2^14 ≤ m < 2^20 are covered by the individual rows of Rounds 9 and 13. Hercher's bound is used only in part 1 of Corollary 1.10, where the paper says so. |
| F-10. The rows of Table 4 were certified in different rounds with different budgets (0.3086 for positive 3x+1 cycles, 0.31353 for negative ones). | 10, 15 | Stated under Table 4 in Section 6: the rows for positive cycles were not recomputed with the later budget, so the bounds for negative cycles are the larger ones. |
| F-11. A draft of this paper said that the countermodel prevents the constant of Theorem 1.6 from exceeding 0.084. | release | Wrong as stated, since the theorem has 0.08501. The paper now says what the countermodel shows: an argument with entropy demand at most 0.31 cannot give more than 0.084; the theorem uses 0.3135 to 0.32. |

## 6. Items of the release checklist

- **Divergence safety.** Every finite replay stops on a stated condition and infers nothing from an orbit that has not been followed to that condition. 3x−1: strict descent within 4,096 odd steps for each of 48,385,614 starts, failure otherwise, with guarded multiplications; all starts descend within 258 steps. 5x+1: replays run for at most the candidate period; the search stops on a return, a smaller value, a certified exit above the height cap 480,311,056, or 21,916 odd steps. 7x+1: replays run for at most the candidate period (at most 571) and stop on a return or on leaving the admissible heights. 3x+1 below 2^14: each of the 9,224,083 remaining starts is followed until it falls below itself, in unbounded integer arithmetic, with no step limit; the certificate is that the program terminates. Section 2.6 of the paper has the same account with the notes concerned.
- **The Round 16 refinement.** The word "optional" is corrected (flag F-1).
- **The 0.323-bit charge of Round 10.** Verified (flag F-4).
- **Compile flags.** Flag F-6.
- **Constants as certified.** The request for this release asked for constants to be printed unrounded. The flag behind it concerned the ζ notes of Round 16, which are in a companion repository. In this paper every constant is printed as the certificate has it, and `audit/statement_constants.py` checks the printed values against the transcripts, including the exact rationals 217809/500000, 10577/20000 and 202173/40000 behind the widths and the height exponent.
- **Credits.** Section 1.4 of the paper credits rStation papers 22, 24, 25, 113, 119, 205 and 237, Solomon, and post 122, each read at the source on 30 November 2026 as far as it is quoted; of Solomon's Zenodo paper only the abstract was read, and Knight's paper was not read. Paper 25 is added to the list of the request because the terminal spacing congruence of Lemma 2.2 is its Theorem 4(3).

## 7. Round 19

The memo stated a block identity, two congruences for a periodic block (the "bi-adic clamp"), a bound for cycles made of r periodic pieces with a sketch of proof, a corollary (no positive cycle of at most 34 pieces), a census, and a remark on Fourier bounds. The audit did the following.

- **Identity and congruences.** Proved (Lemmas 7.1 and 7.2 of the paper), including the extra factor 2 in the modulus 2^(K+1), which is the evenness of one integer N, and the condition N ≠ 0, which holds exactly when the block is not a whole number of laps. Tested in exact arithmetic on 6,000 random words and on 17,520 blocks of 71 integer and rational cycles (`audit/round19/clamp.py`).
- **Theorem.** The proof printed in Section 7.2 was written by the audit. It gives K ≤ L(φ^r − 1)/(φ − 1) and M ≤ L(φ^(r−1) − 1)/(φ − 1) + L′/φ, from which the memo's bound follows. Tested on 30,153 factorizations of random rational cycles for q = 3, 5, 7, from every starting element.
- **First upgrade requested: the logarithmic bound.** The corollary now uses |K ln 2 − M ln 3| ≥ ln(4/3) M^(−4.054323765). The memo compared the two sides at twelve values of M; the paper proves monotonicity (the derivative of the bound is below 1 from M_0 on) and `certificates/round19/corollary19.py` checks both inequalities in rational arithmetic. Certified numbers of pieces: 41 with Hercher's published bound of 7.2·10^10 odd terms (for periods of at most 100 halvings, and also for b(v), |x*(v)| ≤ 2^100); 42 and 43 with the bound 1.375·10^11 of Hercher's Corollary 29, which needs the verification up to 3·2^69 that Barina's computation to 2^71 supplies; 8 and 9 with only M ≥ 2^14 from this paper, for both signs. The value 42 expected in the request is reached only with the second bound.
- **Second upgrade requested: the last piece at the starting element.** It gives the second bound above, valid for both signs. For positive cycles it adds no piece: there M < K/φ, and the first bound then differs from the second by less than 1. The two congruences of a piece are one statement about one integer, so the two inequalities are equivalent. For two pieces the bound has no exponential factor (M ≤ L + L′/φ), and Section 7.4 gives an exact necessary condition.
- **Hercher's bound.** Read at the source: Corollary 24 of Hercher (2023) states more than 7.2·10^10 odd terms; the number 72,057,431,991 of the memo is not printed there, and the certified number of pieces is the same for both. The corrigendum repairs the derivation of inequalities in the proof of Theorem 21 and changes no statement; its text carries no date.
- **Hypotheses.** The memo states the corollary for periods of at most 100 halvings and computes it with b(v) ≤ 2^100. These differ, since b(v) can be as large as 3^M(v). The paper certifies both. The memo's corollary omits the term in χ; the paper keeps it.
- **Census.** Replayed with a separate program that enumerates all 341,905,762 words (`audit/round19/census.cpp`, `census.py`): 20,528,530 cycles in 139 pairs (K, M), and every figure of Table 6, the count 306 (269 in pairs with at least 20 cycles), the percentile 0.496 ± 0.017, the count 38 against 37.2, and the heuristic sums 2.41, 1.28 and 0.92 agree. The supplied program also prints the rate of gcd(C, |D|) = 1 and a percentile of the number of local minima; these were not recomputed and the paper does not use them.
- **Fourier remark.** The request proposed to replace the memo's inequality Σ|Ẑ(t)| ≥ |D| − W by Σ|Ẑ(t)| ≥ W. Both are true: the second holds when Z(0) = 0, by the triangle inequality; the first holds always, by Parseval, and it is the one that shows why bounds on absolute values cannot prove Z(0) = 0. The paper states both (Section 8.2).
- **Literature.** Bernstein (1994) was checked for the 2-adic formula; the comparison with cycles of few local minima follows Hercher's definitions. Simons and de Weger, Terras, Everett, and Belaga and Mignotte were not opened; the paper says so.
- **Minor.** In the supplied test the congruence check is vacuous for the two fixed points (zero blocks), as its output shows.

Because the proofs of Section 7 as printed were written by the auditing system, generation and audit are not separated for that section as they are for the others, and the section has had no independent check.

## 8. Differences from the audited archives

`PROVENANCE.tsv` lists every file under `certificates/` with its SHA-256 and its status. Of the 348 files, 346 are byte-identical to the files at the same paths in the audited material: 54, 33, 59, 31 and 59 files from Rounds 7 to 11, 11, 15, 25, 36 and 21 files from Rounds 12 to 16, and the two files of Round 19. No certificate file was edited. The two other files, `round19/corollary19.py` and its transcript, are new. The 542 archive files that were not carried over are listed at the end of the table.

Not carried over: the material on logarithmic forms, π and ζ of Rounds 12 to 16, which is in the companion repositories; the archive-level README, hash and runner files; the TeX and PDF of the round summaries; and numerical search scripts. The notes of role L of Rounds 7 to 11 are carried over because the notes on cycles refer to them and their programs are part of the archives.

New in this release: `paper.pdf`, `appendix.pdf` and their sources, `verify.py`, `README.md`, this file, `PROVENANCE.tsv`, the `audit/` directory, `certificates/round19/corollary19.py` with its transcript, the licence files, `.zenodo.json` and `.gitattributes`.

The appendix is produced from the proof notes by `tex/make_appendix.py`. It makes typesetting-only substitutions in four notes before conversion (display delimiters and a space after an opening dollar sign); the files in `certificates/` are not changed. Many formulas in the notes are written in running text, and `tex/mdsafe.py` keeps the converter from reading their carets, underscores and asterisks as markup; it checks that the letters, digits and symbols of each converted note equal those of its source. `tex/notes_emphasis.txt` lists the 40 phrases set in italics.

## 9. Checks added during consolidation

- `verify.py` runs every certificate program in one place and compares its output with the reference transcript of the audited archive.
- `audit/imports.py`, `audit/controls.py` and `audit/statement_constants.py` (section 4).
- `certificates/round19/corollary19.py` and the programs of `audit/round19/` (section 7).

## 10. Runs made on this repository

All runs were made on 30 November 2026 on a two-core x86-64 Linux machine with Python 3.13.18, g++ 13.3.0, GMP, MPFR, mpmath 1.4.1, sympy 1.14.0, numpy 2.5.3 and python-flint 0.9.0, on a fresh extraction of the release zip.

- `python3 verify.py --full --jobs 2`: 112 of 112 checks passed, with `SHA256SUMS` verified before and after.
- `python3 audit/run_audit.py`: 44 of 44 programs of the quick set passed, including `statement_constants.py` (26 groups of statements).

The default run (`python3 verify.py`, 99 checks) is a subset of the full run. The quick set takes about a quarter of an hour on one core. Before the release was frozen, every program of the other sets of the runner was also run on the same audit files and passed: the long set (10 programs), set L (13) and set E (3). `audit/round15/r15_tail7.py`, which the runner does not start, was not rerun to completion.

## 11. Limits of this record

- The audit is not a formal verification and was carried out by an AI system.
- The reports of the audits of Rounds 7 to 16 are not reproduced. For those rounds the repository holds the audit programs and, for the longest one, the log of its run.
- The numerical searches that selected the stencils, block lengths and trial weights were not audited. They are not part of any proof: the selected parameters are frozen and certified exactly.
- The notes of role L derive logarithmic forms that the paper does not use. Their audit programs are included and run under `--all`; the bounds actually used are those of the companion paper, whose own audit record applies to them.
- The paper, the arrangement of the appendix, and the proofs of Section 7 were written by the auditing system. The constants of the statements were checked against the transcripts by program, but the text has not been checked by a party independent of its author.
- Literature: the rStation papers and post were read as far as their statements are quoted; of Solomon's paper only the abstract; Knight's paper not at all. Of Hercher's paper the statements used; of Barina (2025) and Bernstein (1994) the abstract and main statement. Steiner, Simons and de Weger, Halbeisen and Hungerbühler, Terras, Everett, and Belaga and Mignotte were not opened. No systematic literature search was made.

## 12. Running the audit programs

```
python3 audit/run_audit.py          # quick set
python3 audit/run_audit.py --all    # every program that the runner can start
python3 audit/run_audit.py --set L  # one set only: quick, long, L or E
python3 audit/run_audit.py --list   # what each program checks
```

`audit/README.md` describes the programs, including the long ones that the runner does not start.
