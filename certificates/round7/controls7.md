# Control corpus and external-input audit

The script controls7.py reconstructs each odd numerator from qx+1 by exact division, retaining its common odd denominator b, then rotates to the least unscaled height before sorting the normalized numerators by rank. It checks both the denominator-cleared recurrence 2^base Y_next = q Y + b 2^e and, on binary masks, 2^e=1+e.

For the sharper curve put a=q 2^(−K/M), g_j=2^(H_j/M), z_j=g_j x_j, x_0=X at least height and r=H_j mod M. The recurrence z_next=a(z_j+g_j/q) around a full period expresses (1−a)z_j as a convex combination of ag_i/q. Indeed the coefficients of u_i=ag_i/q are a^i (1−a)/(1−a^M) in reverse time. They are positive with sum one even when a>1. It follows that |z_next−z_j|≤a(2^Span−1)/q and hence

    |y_r−X 2^(−r/M)| ≤ 2^(−r/M) min(j,M−j) 2^(−K/M)(2^Span−1).

For positive classical rows of span ≤1+β the coefficient of M is at most (2^(1+β)−1)/6. The signed controls also satisfy the displayed pointwise estimate, but the positive-height peeling theorem requires X>0. Negative −17 and the multiplier-five orbit of 13 both have a level-two rank, so their normalization uses 2^e. The positive multiplier-five control 17 obeys the normalization but its endpoint congruence uses 5^ell and the external cycle-height estimate involves log 5. The effective integer theorem here concerns q=3.

The verifier checks the pointwise estimate against outward 96-bit binary bounds on all roots 2^(p/M), certified by exact integer Mth powers. For each available order d through 13 it compares the dth difference with the signed model X 2^(−r/M)(2^(−1/M)−1)^d at the same directed precision, with the exact error allowance 2^d floor(M/2) 2^(−K/M)(2^Span−1). When the unrounded model dominates the allowed error, the corresponding sign is also checked. These are tests on actual cyclic rational trajectories, without artificially multiplying their height. Full higher-order monotonicity across the entire cycle need not occur in this small-period census. The separate tall-case synthetic tests fill that coverage gap.

The D=2 variance is evaluated deterministically for every binary census mask, and every time/phase cell up to one full period on all rows with b≤10,000. Translating the two sample shifts to {0,1} means the mth random product is a symmetric random sign times the ordinary mth difference. The script sums the exact second moments across the finite retained interval, including all levels that fit it. The principal verifier also tests independent large-D cases. All counts are in controls7.out.

## Published power estimates

- M. Waldschmidt, *Linear independence of logarithms of algebraic numbers*, appendix to Chapter 12, explicitly distinguishes |b0+b1 ln2+b2 ln3| ≥ H^(−13.3) for H=max(|b1|,|b2|)≥2 from the sharper exponent 7.616 for sufficiently large H. [Text](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LIL.pdf)
- I. Bondareva, M. Luchin and V. Salikhov, Theorem 1, use the linear-form exponent 4.116201 for H≥H0. No numerical H0 is given in the theorem. [Original](https://www.mathnet.ru/eng/cheb619)
- Q. Wu and L. Wang, Theorem 1, give for each ε>0 the exponent 4.1163051+ε above an effectively computable H0(ε). That statement does not give a numerical H0. [Journal article](https://doi.org/10.1016/j.jnt.2014.03.007)
- N. Gouillon, Corollary 2.3, is fully explicit. Specializing to positive real rational bases at degree one, its constant multiplying h log A1 log A2 is 7200(3.409+1.705). The minimum allowed heights are already at least log 2 and log 3. This published corollary gives no improvement over the 13.3 power. [Original](https://www.numdam.org/item/JTNB_2006__18_1_125_0.pdf)
- J. Hercher, Corollary 24, Table 1, last row, gives more than 7.20×10^10 odd elements. It removes the need for the small-period starting sieve if imported. It does not change the highest power slab or the logarithmic-form exponent. [Article and corrigendum](https://cs.uwaterloo.ca/journals/JIS/VOL26/Hercher/hercher5.html)

I did not locate a published smaller fixed exponent with explicit numerical onset for this homogeneous form that can replace the fully explicit bound directly. The main proof uses Rhin throughout its all-period tail.
