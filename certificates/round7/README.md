# Round 7. Hierarchical differences on Collatz cycle ranks

Start with the six-page paper, `Hierarchical_Differences.pdf`. Its source is included. This archive contains the detailed proofs and complete exact computational certificates for the unrestricted coprime statements. M is the number of odd steps; b is the reduced rational denominator. All logarithms in entropy formulas are base two, and those in linear forms are natural.

## Results and dependencies

| Conclusion | Proof and certificate |
|---|---|
| All-period span > 5/4 using the published all-height 13.3 logarithmic-form estimate | `cf7.md`, `effective7.md`, `quarter7.md`, `g2_audit.md`. All 14 rows, including the partially recovered thirteenth level, are in `quarter7.out`. |
| All-period span > 13/10 using a separate derived homogeneous estimate | `pade7.md`, independent `pade_audit7.md`, and `thirteen_tenths.md`. The effective numerical onset is below the end of the finite CF certificate. The 62 height subslabs are in `thirteen_tenths.out`. |
| Eventual span > 1.42685 and eventual b > M^1.2768 at span ≤ 4/3 | `asym7.md` and `asym7.py`. These two conclusions use the Bondareva–Luchin–Salikhov bound; their onsets are unspecified. |
| Peeling and partial reconstruction, for integer and rational rows | `peel7.md`, `asym7.md`, `interp7.py`, `asym_fiber7.py`. The last two programs test numerically enclosed geometric curves with deliberately adverse errors. |
| Exact finite-interval variance, Gibbs entropy and mask occupancy dependence | `variance7.md`, `binomial7.py`, `peel7.md`, `g2_audit.md`, independently `g2_bound7.md`. No periodic boundary hypothesis is needed. |
| Limits of the uniform spectral-majorant and jitter approach | Final section of `peel7.md`. The obstruction concerns the specified proof technique, not the possible spans of actual cycles. |
| Sieve, power slabs, controls and source checks | `small_cycles.py`, `cf7.py`, `controls7.md` and `controls7.py`. The 108 CF slabs are recorded in `cf7.out`; the full 96,134-necklace input file is included. |

Earlier working estimates included for comparison are independent pairs at 1.1908, ordinary determinants at 1.2337, signed determinants at 1.2449, and Padé whole-slab estimates at 1.267 and 1.28. The main conclusions above use the strongest verified combination of these calculations. A refinement of the homogeneous logarithmic-form estimate removes the prefactor throughout M≥2, M<K<2M; its proof and numeric checks are in `pade_uniform7.md` and its script. The 13/10 exclusion only needs the explicit large-period version in `pade7.md`.

## Reproduction

Unzip the archive and run `python3 verify_all.py --jobs 4`. The checkers use standard-library Python 3.10+ and operate offline. Every script with a matching `.out` file runs in its own process; the verifier compares all stdout against that file. The observed complete run is `verification_run.txt`. Some large comparisons involve integers with hundreds of thousands of bits. Runtime varies by machine. Exact tests use integer powers or directed rational intervals. Rounded numerical displays have no role in accepting a proof inequality. The output is a collection of numerical certificates and finite checks; the general theorem proofs are provided as mathematical arguments. To verify file integrity run `sha256sum -c SHA256SUMS` on systems with GNU coreutils.

## External sources

- The explicit 13.3 exponent and height range are in Waldschmidt's exposition, which attributes the bound to Rhin and Toffin. [Published statement](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/50.pdf).
- Bondareva, Luchin and Salikhov, Theorem 1, exponent 4.116201 with unspecified initial height. [Original article](https://www.mathnet.ru/eng/cheb619).
- Rosser–Schoenfeld, Theorems 12 and 13; Broadbent, Kadiri, Lumley, Ng and Wilk, Corollary 2.1. These prime-sum estimates enter the independently derived homogeneous estimate; the authors of those estimates are not being credited with this derived Collatz exclusion. [Rosser–Schoenfeld](https://doi.org/10.1215/ijm/1255631807) and [Broadbent et al.](https://doi.org/10.1090/mcom/3643).
- Hercher, Corollary 24, used solely for the optional finite-range extension at span 3/2. [Article and corrigendum](https://cs.uwaterloo.ca/journals/JIS/VOL26/Hercher/hercher5.html).

No proof-assistant formalization or external mathematical referee report is asserted.
