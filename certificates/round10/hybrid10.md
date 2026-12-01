# Conditional paired-energy implications

Let E_m(u) be the count of **ordered** quadruples in [0,m) with absolute difference of 2+2 sums of f_i=2^{-i/m} at most u. Write θ=log₂3. In addition to the audited Round 9 results, assume for some fixed 0≤c<1, uniformly for the tolerances used below and all fixed implied constants,

    E_m(u) ≤ m^{o(1)} (m^{2+c}+u m^4).                         (H_c)

The clean conditional conclusions at c=0 require only E_m(m^{-2})≤m^{2+o(1)}: quantize pair sums to cells of width m^{-2} with occupancies a_j. Each of O(1+u m²) permitted cell offsets contributes ≤sum a_j²≤E_m(m^{-2}) by Cauchy–Schwarz. At c>0 this deduction costs an extra m^c on the volume term. Below, statements invoking nonzero c assume (H_c) itself.

Under (H_0), every sufficiently long nontrivial primitive integer cycle has span >1.460 and every sufficiently long primitive positive rational cycle of span ≤4/3 has reduced denominator b>M^1.79 for the full odd period M. The respective exact normalized entropy margins in the archive exceed .008 and .0027. Even (H_0.15) implies eventual integer span >1.430. These implications use the banked BLS height ceiling p≤5.116201; there is no numerical onset here. The energy hypothesis remains open.

## Collision proof

Fix a finite sampling width D and a common retained backward phase cell. Different levels use independent centers and may use different nondegenerate ordered shifts. All centers are rank-uniform on the retained set C'. Under a contrary polynomial-denominator assumption each of O(log m) cells is cut a bounded number of times per step. For these fixed-scale stencils discard very small cells (size <sqrt(m)) before trimming O_D(1) at endpoints. This discards o(m) ranks and makes the retained-to-original size ratio tend to one uniformly on survivors. Rank entropy per center averages log₂ m−o(log m) by the cell entropy bound. In each restricted quadruple count the unrestricted energy upper bound on all m ranks is valid. We work after passage to a subsequence on which p=lim log_m max(m,X), v=lim log_m g and d=lim log_m b exist, with 0≤v≤1.

For a second-order fixed-spacing stencil on the centered lap, its reduced ordinate P_i is αX f_i+O_D(m), with |α| comparable to m^{-2}. Similarly the coefficients at orders 0 and 1 are comparable to 1 and m^{-1}. The actual integer comparison is obtained by multiplication by b. At p≥3, the total size of a pair of the order-two tail ordinates is O_D(m+X/m²). Hence collision of the four-center 10-term sum first requires the two leading pair sums of the f_i's to coincide within O_D(m/X+m^{-2}). The number of permitted head quadruples is bounded by that tolerance energy. A useful elementary point: for p=3 understood as a limiting power, all these tolerances allow an extra m^{o(1)} factor.

Fix these head ranks; their exact values come from the reference lap. In the tail the two order-two coefficient sizes α,α' may differ (including in sign). A collision requires
     
    |αX(f_i−f_j)+α'X(f_u−f_v)−t| ≤ C_D m
    
for a fixed real t, uniformly over all top sheet choices described below. Quantize each of the two ordinate sets αX f_i and α'X f_i into bins of width C_D m. The integer-bin difference on each side differs from the true scaled difference by <1. At most seven integer offsets need be considered. For each offset h, let R and R' count bin differences in the two sets. Cauchy gives sum_s R(s)R'(h−s) ≤ sqrt(sum R² sum R'²). Each squared norm is at most the corresponding fourfold *quadruple* count E_m(O_D(m³/X)), since equality of two rounded differences gives real difference <2 bin widths. This bounds feasible tail quadruples independently of the translation or of the choice of top sheet. With identical kernels and exact unrounded ordinates this reduces to the usual E_2 shift upper bound. When the leading coefficient is very small, the rank-dimension bound saturates at zero; we use this tail only when p≥3.

The resulting reduced rank dimensions (in bits per log₂m) are as follows. A header with one singleton instead of a two-sum loses only m^{o(1)} ambiguity in p≥2, by consecutive spacing ≫X/m vs remaining term amplitude O(m+X/m); the following singleton of first differences, if used in p≥3, has spacing ≫X/m² against O(m+X/m²). The reported loss is for a *given opposing center* at each such level.

* Pure head pair, centered lap: min(2−c,p−1) from source noise O(m/X).
* One singleton and two order-one tails (5 terms), p≥2: 1+min(2−c,p−2).
* One head pair and two order-two tails (10 terms), p≥3: 2−c+min(2−c,p−3). Here the head tolerance is O_D(m^{-2+o(1)}).
* Two singletons of orders zero and one followed by two order-two tails (11 terms), p≥3: 2+min(2−c,p−3).

For example two random four-center samples have denominator |C'|^8 in their collision probability. The count n_H·n_T bounds the numerator, so Shannon entropy ≥−log₂ collision probability gives those rank dimensions even when individual rank recovery is impossible.

## Full primitive period

For each of the last three rows, lift only one highest-order tail center to a uniform sheet among g copies of its rank. Use the banked unit-rank return generator τ+s m and fixed nonzero shift spacings. Then the model error for an order-a top ordinate is O_D,R(m+M/m^a), hence O_D,R(m) for a≥1 and M≤m². The preceding bin-based count of *feasible rank quadruples* is uniform over both sheets. For each such collection of ranks and fixed opposing sheet, reduction modulo b after subtracting the other known terms leaves at most G_s=gcd(b,P(v_s)) possibilities for the first sheet, by the Round 8 order theorem. The signed product P is the corresponding first- or second-difference product. Hence the conditional collision probability gains a factor G_s/g. Disclose s and the two top stencils for the lower entropy, take the logarithm, then average. The Round 8 small-order/large-order lemma gives E log G_s=o(log m) in the successive limits m→∞, then its order cutoff and R→∞ at fixed D, then D→∞. Thus add v to each of these three rank dimensions. One never needs the mean of G_s itself. In the pure head row a lifted singleton has error O(M), and distinct sheets at the same rank have distinct residues modulo b, giving min(2−c+v,p−1) as an additional bound. The centered pure row stays available separately.

When M≥m² with m→∞ and k<2m the banked full one-mark count yields liminf log_M b≥3θ−5.116201/2>2. For bounded m≥2 the allowed marked fraction (floor(m/3)+1)/m is at most 2/3 and the height X is bounded independently of growing M, by the reduced-slope height bound. The same temporal spacing count gives exponent at least 3θ/2>2; choose its word length by the globally bounded ordinates (no extraneous +m is needed in this branch). If k≥2m with m→∞ then x_max is bounded and the allowed fraction tends to 1/3. At m=1, k≥2, all integer-scaled ordinates Y_j lie between 0 and 8b by the height bound. Iterating forward gives 2^{kℓ}Y_{j+ℓ}=3^ℓY_j+b·A(words); each length-ℓ mark word fixes Y_j modulo 2^{kℓ} since 3 is odd. For ℓ=ceil(log₂(8b+1)/k), the 2^ℓ words cover at most that many distinct Y_j. Thus M≤2(8b+1)^{1/k}≤2(8b+1)^{1/2}, which suffices. This last argument removes the prior one-factor bound θ for this fixed reduced period.

## Mark charges

A pair of independent leading binary bits on one cell has binomial law in the pure centered-lap case. On two different laps its conditional law is a sum of independent Bernoulli variables with possibly differing parameters. Its entropy still has upper bound 1.5: holding p+q fixed, replacing p,q by their common average shifts equal masses from the center of the three-point law to both endpoints. This increases entropy up to that average, since the central mass squared is at least four times the product of the endpoint masses throughout (the derivative in the parameter pq equals log[P_1²/(P_0 P_2)]). For common p the entropy is 2h(p)−2p(1−p) with maximum 1.5 at p=1/2 by differentiation.

For n=5 or 11 terms the scalar coefficients sum to 1 and signed tails are independent and symmetric. The banked bounded-interval Plancherel argument gives the limiting cellwise squared-moment bound E[(2W−1)²]≤n, using either a centered or a true full-period highest tail, then taking D→∞. For the 10-term row the scalar coefficients sum to 2. Put s=2p−1 with centered-lap bit density p on the untrimmed cell at the given time. Two leading draws have E[(2(W_0+W_1)−2)²]=2+2s²+o(1). The centered order-two level has signed normalized variance ≤4(1−s²)+o(1) by zero-extending the mask after subtracting its own p, which has no effect on a difference within the cell. Its finite-width constant is 4(D/(D−1))² times the retained-cell ratio. The lifted order-two level costs at most 4+o(1) using the constant center 1/2 globally. All cross terms vanish by independence and sign-symmetry given the cell and temporal generator. Thus the total limiting bound is at most 10. No full-lap equality to the centered-lap bit density is needed.

In the above charge, the variable 2W−sum(integer coefficients) has support −n,−n+2,...,n. A Gibbs trial proportional to t^{j²} yields the upward rounded budgets h_5=2.198895, h_10=2.707463, h_11=2.776461. Subtract the banked disjoint two-time mark savings with the same trial: for (3,4) the certified drops are .0324623,.1739255,.204065; for (9,8) they are 0,.0001141,.0002975. Both correspond to savings from upper comparison budgets, without any independence hypothesis across time. The combined charges use f_1=B−(2−θ), f_2=(2θ−3)−B+(2−θ), or at B=1/3 use f_1=0, f_2=B−(2θ−3). There is no need to change the matching when the leading coefficient sum becomes two: the common additive constants in the recurrence are known.

## Exact crossover and slabs

At high power p≥5 the single-time ratio targets against the Round 9 four-level cost h_4=2.897193197 are (4−2c)/h_10>4/h_4 and (4−c)/h_11>4/h_4. Thus c<379460394/2897193197 and c<482928788/2897193197, respectively, suffice in this single-time comparison. These are approximately .130975 and .166688. The conditional optimization uses the stronger two-time budgets.

The exact affine clipping in hybrid10.py tests θL≤A(B)(p+γ(1+v)) for every available rank dimension L with M≤m², where A(B) is the corresponding mark charge. In the counterexample problem involving min(2−c+v,p−1), take a union of the two appropriate halfplanes, exhausting both cases. Split at the partial/full transitions and old slab boundaries. Existing full/partial lower dimensions and two-basis bounds remain available independently. For B=.460, γ=0 and B=1/3, γ=1.7900 all six strips at c=0 are empty with strict rational slack as reported. The same check at c=.15 and B=.430 excludes the integer contrary halfplanes. Code also directly tests Cauchy, histograms, shifted cross-energies and the m=1 ceiling.

These thresholds are deductions from H_c, not estimates of the true exponential energy. The empirical table provides no proof of H_0.

## Which periods satisfy the energy hypothesis unconditionally?

The dyadic estimate in energy_lit.md gives ∑_{Q/2<m≤Q} E_m(m^{-2}) ≪ Q³ exp(C sqrt(log Q)). For fixed η>0 let B_Q comprise the integers m in that range with E_m(m^{-2})>m^{2+η}. Markov's inequality gives |B_Q| ≪ Q^{1−η}exp(C sqrt(log Q)), and outside B_Q the binning argument above gives simultaneously E_m(u) ≪ m^η(m²+u m⁴) for *all* u. This factor m^η multiplies BOTH terms, so the individual rank dimensions lose η for pure, 5-term and 11-term estimates and 2η for the 10-term estimate (which uses two energies). The other rank dimensions and upper costs do not change. All constants in the Markov statement are independent of Q. An alternative with η=(log Q)^{-1/3} gives O(Q exp(−(log Q)^{2/3}/2)) exceptions and the original H_0 dimensions, without a fixed power saving. Here and in these big-O statements, Q is sufficiently large.

The exact halfplane verifier checks the following eventual exponents outside B_Q. B is the improvement parameter in Span>1+B, Γ the exponent in b>M^Γ at Span≤4/3. The exception described here is in the **reduced odd period** m.

|η|B|Γ|verified normalized slack on the integer/rational contradictions|
|---|---|---|---|
|1/2000|.460|1.790|.006, .001|
|1/100|.457|1.760|.0001, .0001|
|1/20|.448|1.640|.0001, .0001|
|1/10|.436|1.510|.0001, .0001|

**The arithmetic limitation matters.** These generic statements do not imply an improved uniform exclusion for actual cycle candidates. In fact the elementary reduced height bound gives |θ−k/m|≪1/X at bounded span, and if X>m^{2+ε} the reduced fraction is a continued-fraction convergent to θ by Legendre's criterion. Cases remaining after the one-mark estimate are precisely in this numerically sparse regime. For example, if b≤M^1.79 and Span≤4/3, then m bounded is already excluded as proved above. At growing m the one-mark count gives

    θ log M ≤ (1/3+o(1))(log b+log(X+m))+o(log M).

Consequently log(X+m)/log M ≥3θ−1.79−o(1)>2.96. In particular X>m^{2.9}, so k/m must be a convergent. The ceiling log(X+m)/log m≤5.116201+o(1) also yields m>M^.57 eventually. For Q/2<M≤Q any potential weak-denominator row thus has full period a multiple of a convergent denominator m≫Q^.57. Convergent denominators at least double every two consecutive transitions, so O(log Q) choices of m suffice and they give at most O(Q^.43 log Q) such full periods even **without** Huang. For integers in the proposed improved span range the same one-mark bound at B=.46 gives log(X+m)/log m ≥θ/.46−o(1)>3.4, again a convergent denominator. Thus even the fixed-power exceptions can contain *all* unresolved cycle periods. To use the surface bound for a uniform Collatz theorem it suffices to prove H_0 along the convergent denominators in the uncovered slabs, uniformly enough for each fixed range of tolerances. The empirical estimates at other m cannot establish this.
