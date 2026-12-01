# Hierarchical reconstruction from a rank-ordered rational cycle

Let X be the value at the minimum-height rank of a positive classical rational cycle with M distinct odd positions, binary excess e, span w≤1+β≤2, and q=3. Subscripts in differences in this file use ordinary rank order and never wrap around the endpoints of the interval. Write a=2^(−1/M), g_j=2^(H_j/M) and z_j=g_j x_j. The known affine recurrence is z_{j+1}=v(z_j+g_j/3), where v=3·2^(−K/M)<1. Unroll this equality once around the cycle. The quantity (1−v)z_j lies between the smallest and largest vg_i/3, because it is a convex average of these values. Subtracting (1−v)z_j from vg_j/3 gives

    |z_{j+1}−z_j| ≤ v(2^w−1)/3.

Going around the shorter arc from position 0 to j, using z_0=X and y_t=2^(−t/M)z_j at rank t, gives
|y_t−Xa^t|≤floor(M/2) v(2^w−1)/3. In particular one may take E=M(2^(1+β)−1)/6≤M/2. Clearing a common denominator b multiplies the entire signal, the approximation and its error by b; every bound on fibers below is therefore unchanged.

## Size and gap, including coincident offsets

A mixed term of level m is the product of m shift differences applied to y at J. For a single difference write its generating polynomial as z^u−z^v with u≠v, 0≤u,v<D. Coefficients may cancel or combine at any final offset. All offsets including J are in [0,M−1]. More generally the argument allows a common translation and signed u,v, provided the total smallest exponent is nonnegative, the largest exponent is at most m(D−1), and each absolute nonzero spacing is at most D. Let M≥2D. The elementary inequalities for 0≤h≤M are

    1−a^h ≥ h/(2M),     1−a^h ≤ h/M.

The first follows from concavity of 1−2^(−x) on [0,1] and its values 0,1/2 at the endpoints. For the second use 1−exp(−x)≤x and ln 2<1. Reversing any factor's orientation just multiplies the product by −1. The smallest shifted rank t is nonnegative and at most M−1; thus a^t≥1/2. The exact geometric contribution G is therefore
X a^t times a product of m nonzero numbers ±(1−a^{h_i}). It has constant sign for all J and |G|≤X(D/M)^m. Every linear deviation from this geometric value has absolute value at most 2^m E. This follows by expanding before collecting terms and using the triangle inequality.

For the change in J by one, there is one additional factor z−1, spacing 1. Its geometric magnitude is at least X·prod_i(h_i)/(2^(m+2) M^(m+1)). Its error is at most 2^(m+1)E≤2^m M. Suppose X≥C_r M^(r+1), C_r=2^(2r+1), 0≤m<r. Then for all m≤r−1, the latter error is at most half the geometric lower bound, even after dropping prod_i(h_i)≥1. Each m-level term is strictly monotone in J with constant signed adjacent gap of magnitude at least

    X prod_i(h_i)/(2^(m+3) M^(m+1)).

This proof includes all signed offset collisions, including repeated choices at different pairs. It shows that the first through rth differences have a fixed nonzero sign, and the zeroth through (r−1)st difference functions are strictly monotone. Strict monotonicity of the rth function at this height is not required or inferred. The size bound on each level m≤r−1 is 2X(D/M)^m: the approximate-curve error is ≤2^(m−1)M≤X(D/M)^m. These inequalities continue to hold for all real signals satisfying the stated error and height hypotheses.

## Exact fiber count

Fix the phase cell and all shift pairs, and retain a common cell interval where every translated rank remains inside. Given V and the recovered coordinates below level m, subtract their contributions. The result is its mth term plus a tail bounded in absolute value by 4X(D/M)^(m+1), using the geometric series and D/M≤1/2. Distinct candidate mth terms are spaced by at least X/(2^(m+3)M^(m+1)). Consequently at level m<r−1 there are at most

    1+floor(2^(m+6)D^(m+1)/prod_i h_i)

possible base ranks. At level r−1 the tail is exactly zero and there is a single possible rank. Multiplying these bounds gives a valid fiber bound for the whole independent tuple, including at any overlaps among its coordinates and their supports. In particular one may use F_r=product_{m=0}^{r−2}(1+2^(m+6)D^(m+1)); F_1=1. If the common trimmed cells contain N positions and number at most T then choosing cell C with probability proportional to its size and choosing r independent uniform bases in it gives
H(V | C)≥r(log₂N−log₂T)−log₂ F_r. Indeed one may condition further on all shifts; the independent conditional rank entropy is r(log₂ N−H(C)), and, given V,C and the shifts, the tuple entropy is at most log₂ F_r. No additional entropy for describing the random shifts is needed.

The script encloses a by a rigorously verified binary interval, constructs hostile rounded/geometric signals with alternating maximal errors and seeded irregular errors at the exact threshold C_r M^(r+1), and checks all signed forward gap and size inequalities for r from 1 to 13. Synthetic height controls are distinguished from actual cycles because the high-order height hypotheses need not be met in a finite cycle census.

## Fewer terms using determinants

Write T_t=t(t−1)/2. For a block of that order choose t uniform offsets U_1,…,U_t in {0,…,D−1}, first independently, then condition all distinct. At a point z on the unit circle, the determinant

    det [(z^{U_i})^j]_{1≤i≤t, 0≤j<t} = product_{i<j}(z^{U_j}−z^{U_i})

is a product of T_t nondegenerate difference factors. The determinant expansion has at most t! signed unit terms before collection. Every shift lies in [0,T_t(D−1)]. Swapping two offset labels negates the kernel, so its response to any fixed input has mean zero. The expected squared modulus under independent offsets is t! det G where G_{jk}=E [conj(z^{jU}) z^{kU}]. Expand the two determinants: for each of the t! first permutations, relabel the second permutation relative to the first; independence of rows produces precisely the determinant expansion of G, with the same sign. G is a Gram matrix with diagonal one, so 0≤det G≤1 by Gram–Schmidt. Repeated offsets give zero determinant. Conditional on distinct offsets the expected squared multiplier is thus at most t! D^t/(D)_t, simultaneously at every frequency. For t=2 this is the elementary pair estimate. For t=3 the order is three and there are six signed unit terms. For t=4 order six needs only 24 rather than 64 terms.

Use independent blocks for a partition of m into triangular numbers. Their expected squared multipliers multiply, and all rank displacement and peeling bounds still apply. The optimal bound among these decompositions has the exact recurrence

    κ_0=1;  κ_m=min_{t≥2, T_t≤m, t≤D} κ_{m−T_t} t! D^t/(D)_t.

To treat a finite cell, center its data by its own mean and extend by zero outside the cell. The output on the retained bases equals the original response, since the full support of every translated kernel is inside the cell, and each positive-order kernel has coefficient sum zero. For any finite input g,
∑_h |g_h|² = integral_0^1 |∑_h g_h e^(2πihθ)|² dθ
by expanding and integrating monomials; convolution multiplies the two polynomials. Dropping terms with base rank outside the retained cell only decreases the sum. Thus each new value κ_m replaces the original pair estimate in the same finite-cell formulas, including the factor untrimmed-size / retained-size. This proof works with a nonperiodic finite interval.

For absolute term-count growth at unbounded order, choose greedily the largest T_t≤m. Then m−T_t<t. Charge the residual order by using individual pairs, obtaining ≤t! 2^t signed unit terms and t≈sqrt(2m). The whole r-level expression has at most r exp(O(sqrt(r) log r)) signed unit terms prior to collection. With D sufficiently large for each fixed r, the same subexponential inequality holds for the second moments. The normalized standard entropy upper bound divided by r tends to zero. This verifies that independent shift pairs imposed the previously suspected limit; theorem statements about classical integer cycles still depend on how many nonnegligible differences are available at their height.

## Optional square orders via signed determinants

For another block, choose iid triangular differences U_i=A_i−B_i of independent uniform offsets. Require U_i≠0 and |U_i|≠|U_j|. Since every atom of U_i has probability ≤1/D, the probability of discarded choices is at most [t+2 binom(t,2)]/D=t²/D. Take D>t². The signed determinant of Q_{ij}=z^{jU_i}−z^{−jU_i} for 1≤i,j≤t is a product of exactly t² nondegenerate difference factors:
    
    det Q = ∏_i(z^{U_i}−z^{−U_i})
            ∏_{i<j}(z^{U_j}−z^{U_i})(1−z^{−U_i−U_j}).

Indeed (x^j−x^{−j})/(x−x^{-1}) is a monic polynomial of degree j−1 in x+x^{-1}, by the recurrence p_j(t)=t p_{j-1}(t)−p_{j-2}(t). Factor the row terms, then apply Vandermonde in x_i+x_i^{−1} and factor each difference. As a formal Laurent polynomial the product is nonzero. Use the same circular frequency on each factor. For distinct |U_i|, nonzero samples, the spacings 2|U_i|, |U_j−U_i|, |U_i+U_j| are all positive and bounded by 2(D−1). Its expansion has at most 2^t t! signed unit terms. A fixed shift by t(t+1)(D−1)/2 makes all support nonnegative and at most t(t+1)(D−1)≤2t²(D−1). This can also be seen directly in each determinant term. Multiplication by this monomial affects neither variance nor the sign symmetry. At t≥2 swapping row labels reverses sign; at t=1 interchange A_1 and B_1.

The iid second moment is again t! det G, now with diagonal
E|z^{jU}−z^{−jU}|²=2(1−|φ_D(2jθ)|²)≤2, because U is a difference of iid uniforms. Hence it is at most 2^t t!. Every discarded sample gives a zero determinant (a zero row or two equal/opposite rows). The conditioned second moment is thus at most 2^t t!/(1−t²/D). Use m=t² as an extra option in the preceding cost recurrence. A portfolio mixing both determinants can uniformly use D_eff=2D for trimming and peeling, and assumes M≥4D. The explicit polynomial C_r stays the same. For m=4 or 9, the limiting costs are then ≤8 or 48 instead of ≤12 or 144. These are certified improvements within this family; no optimality beyond it is assumed.

## A limitation of uniform multiplier bounds followed by jitter

For every nonzero scalar shift polynomial K with integer coefficients and (z−1)^m dividing K, m≥1, one has ∑|c_i|≥2m and ∑c_i²≥2m. To see this write the positive and negative coefficients as the multiplicities of two disjoint multisets of indices. They have the same size s because K(1)=0. Differentiating the polynomial at 1 through order m−1 equates the falling-factorial moments of the two multisets, hence their ordinary power sums through order m−1, since the falling factorials form a monic triangular basis. If s<m then Newton's identities recover all s elementary symmetric functions from the first s ordinary powers. The two monic polynomials with these indices as roots would be equal, contrary to disjointness and K≠0. Thus s≥m, and integer coefficients satisfy c_i²≥|c_i|. Translates of signed Laurent kernels give the same conclusion. This bound is attained for m=1,2,3 by binomials, a product of two generic binomials, and a size-three determinant with distinct term exponents, respectively.

For random such kernels, integrating the expected squared multiplier in frequency gives the expected ∑c_i². Therefore any uniform upper bound on that multiplier is at least 2m. The same conclusion holds after summing expected squared multipliers across independent levels, and gives at least 1+r(r−1) at level count r. A uniform multiplier certificate that then bounds an eligible binary cell by ambient variance 1/4 and applies only Gaussian jitter cannot obtain a one-step entropy upper constant below [log₂(2πe((1+r(r−1))/4+1/12))]/2. This is a lower bound on what that particular certificate can output; it is not a lower bound on the true entropy of the sampled bits. At r=13 this forces the full-peeling dimension/entropy quotient against height exponent 14.3 below 1/3. The exact integer comparison in the verifier uses 2πe>16 and log₂3<8/5. These lower bounds do not apply to other ways of controlling the law jointly in space, time or among the separate levels.

In the interpolation version the coefficient of log₂ M certified for the rank entropy at a test height X=M^(p+o(1)), p≥2, is d_r(p)=min(r,p−1): the mth rank, 0≤m<r, contributes at most the unit attained by the lower-bound argument, and the interpolating calculation uses max(0,min(1,p−m−1)) as its contribution. Summing those specific contributions gives the displayed d_r(p). This statement is about the proved formula for that lower bound, not an obstruction to discovering a better one. A contradiction at density β would require d_r(p) log₂3>β p h_r, where h_r is the entropy coefficient the upper-bound certificate supplies. At p=143/10, the inequality goes the other way at β=1/3 for every r. For r=1 use h_1=1 (the binary bound). For r=2 one can even substitute 1 in this comparison. For 3≤r≤14 use the preceding Gaussian floor with 2πe>16; the 12 exact integer comparisons are in the script. At r=14 the dimension is 13.3; for r>14 the dimension stays fixed and the floor on h_r increases, proving the rest. This is a nonattainment result for this interpolation and uniform-frequency/jitter method at that height. No claim that integer cycles actually realize that height is needed: a uniform argument relying only on the supplied upper height bound must handle it or otherwise eliminate it.

The identical strict comparisons hold at p=25/2, the largest height exponent of the supplemental elementary logarithm estimate, with d_r(p) saturating at 11.5 for r≥12; all of them are included in the verifier. Thus the same Gaussian certificate barrier persists at that height as well.

At p=4, an allowed asymptotic height, the same calculation prevents reaching β=1/2 via this method, including interpolation and any integral scalar stencils of positive level. Levels 1 and 2 can use the stronger entropy constants 1 and the three-bit constant 1+H₂(1/4)>8/5, respectively. For r≥3, d_r(4)=3 and its Gaussian floor only increases, starting at n=7. The same exact upper comparison for log₂3 and lower for 2πe works. The alternative three-level Gibbs constant yielded elsewhere in this round also exceeds 12/5; substituting that constant at r=3 would still not attain β=1/2 here. Dependence between levels or time coordinates, band-limited masks, and sharper entropy or height/spacing theorems are all outside this nonattainment statement.

A sharper single height p=207/20=10.35 witnesses the β=1/3 obstruction even for the supplemental improved height cap p≤11. Use θ<317/200 from 3^200<2^317 and 2πe>17, verified with the first six terms of exp(1) and Machin's identity with alternating atan bounds. For each r=3,…,14 compare [17((1+r(r−1))/4+1/12)]^(1/2) to 2^[3 min(r,p−1) (317/200)/p] by raising both sides to an integer power; all strict inequalities hold. For r=1,2 the individual entropy constant one already suffices to show that the ratio is below 1/3. At higher r the lower dimension in this argument stays at 187/20 while the Gaussian floor increases. The tightest levels are 9 and 10. Thus a smaller upper bound on X alone, even as far as M^11, leaves an intermediate-height obstacle for this particular pair of inequalities.
