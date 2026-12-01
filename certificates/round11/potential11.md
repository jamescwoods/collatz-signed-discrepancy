# Mean-height rational denominator bounds and the squared excess

Every cycle below is primitive and positive unless stated otherwise. Set M=gm, K=gk, θ=log₂3 and h_j=2^(i_j/m+e_j), using the minimum reduced height as origin. Put U_j=2^e_j−1 and Q=mean U_j². The reduced odd denominator of x_j is b, constant around the cycle. The following bounds place no restriction on span, g, or the maximum excess:

* If mean h ≤ 3/2, then b > max(2^(−256) M^1.47, 2^(−335) M^(3/2)).
* If Δ_h ≤ 1/32, then b > 2^(−202) M^2.75.
* For a nontrivial positive integer 3x+1 cycle, Q > .067.

The first exponent has a larger normalized numerical margin. In the second term of the maximum, the exponent 3/2 and the smaller prefactor follow from a finer rational partition. These three statements use the banked uniform Round 9 logarithmic form with exponent 4.131375. With the moderate-prefactor logarithmic forms in logthree11.md there is a further unconditional conclusion at mean h≤3/2, namely b>max(2^(−5800)M^1.51, 2^(−55700)M^1.515), and the second profile gives b>2^(−4200)M^1.516 when using the explicit prime-function bridge of psi11.py. All logs in entropy calculations have base two.

## Total variation and modular recovery

Write a=3·2^(−k/m)<1 and z_j=h_j x_j. Summing the affine recurrence gives mean z=mean h/(2^(k/m)−3). Iterating the recurrence around the finite cycle gives
     
    (1−a)z_j=(a/3)·sum_(r=1)^M p_r h_(j−r),   p_r=(1−a)a^(r−1)/(1−a^M).

Thus Δz_j=(a/3)(h_j−sum_r p_r h_(j−r)). The diagonal mass p_M cancels. For each real t the triangle inequality gives

    TV z ≤ (2a/3)(1−p_M) sum_j |h_j−t|.

One may minimize over t (any median suffices) or choose t=1, obtaining the bound with M(mean h−1). The operator norm before restricting h to cycle heights is exactly 2(1−p_M), witnessed by a vector supported at one site. On any circle, its total upward variation is half its total variation; hence osc(z)≤TV(z)/2. In particular if g=1 then all rank ordinates satisfy |2^e x−X·2^(−i/m)|≤(a/3)(1−p_M)m(mean h−1) for any reference X equal to one of the z's. This needs no individual bound on the marks.

The integer Y_j=b·2^e x_j uniquely determines x_j: its 2-adic valuation is e_j and its odd part is bx_j. Across a primitive cycle the Y_j are distinct. The base clock d_j=(k+i_(j+1)−i_j)/m is a nonnegative integer and

    2^d_j Y_(j+1)=3Y_j+b·2^e_j.

Given d and e on ℓ positions, iteration gives 2^D Y_end=3^ℓ Y_start+A, with D the sum of the d's and A fixed. Thus these symbols determine Y_end modulo 3^ℓ and Y_start modulo 2^D. If a positive integer T has mean at most Q₀ then floor(T/Q₀) has entropy at most two bits for integer Q₀≥1: relative entropy against P(r)=2^(−r−1) gives H≤1+E r≤2. Consequently a cell determining the clock and ℓ marks, augmented by that quotient of the unknown ordinate, distinguish all M possible terminal positions, provided 3^ℓ≥E Y. One can instead recover the original odd numerator with modulus 2·3^ℓ by supplying ℓ+1 marks. The proof does not require an L∞ height restriction.

The inequalities E Y≤E z·b ≤ m·b·mean h/(3Λ) follow from h≥2^e and exp(Λ/m)−1≥Λ/m, where Λ=k ln2−m ln3. At mean h≤1.5, use

    E Y < b·2^73 m^5.131375 .

For Δ_h≤1/32, mean h<1/ln 2+1/32<1.5, so the same cap applies.

## Position-aware one-factor estimate

First suppose m≥2^22 and θ<k/m<θ+10^(−5). The rank rotation sends x=i/m to x+c_m modulo one, c_m=2−k/m in [.41502,.41505]. The base clock equals one on the source arc [1−c_m,1), with targets in [0,c_m). These edges are pairwise disjoint since c_m<1/2. Legality requires e_source≤e_target. Dropping every other constraint gives an upper partition bound.

Divide [0,1) into L=1024 equal bins. For bin j the code constructs A_j≥2^(−3·2^(j/L)), with A_j≤1/8. To do so integer powers certify w=floor(1024·2^(j/L)) and then A_j=ceil(2^20·2^(−3w/1024))/2^20. Give a symbol e at rank i the weight A_j^(2^e−1). Its information cost −log weight is at most 3·2^(i/m)U, even at a bin endpoint. For ℓ positions, the base-clock cuts and translates of the grid give at most 2L(ℓ+1) circular phase cells, regardless of g. The grid and all d's are fixed on each cell. Relative entropy against the normalized window weights gives mark-word entropy conditional on the cell at most mean log Z_window+3ℓΔ_h.

For a free symbol of activity u, define an upper bound Z(u)=1+u+u³/(1−u⁴). With source activity u and target activity v, sum over e_source=0,1,≥2; this gives a pair-partition upper bound

    D(u,v)=Z(v)+u(Z(v)−1)+(Z(u)−1−u)(Z(v)−1−v).

Both increase in the activities. For each rank on the singleton arc [c_m,1−c_m) count its single-site partition, and for each source count its dimer partition. The expectation over a stationary length-ℓ window equals ℓ times the mean of the infinite-line pressure plus at most one boundary correction. In detail, if Z_s,Z_t,Z_st denote the *exact* one- and two-site sums, it equals ℓ times the mean singleton-and-dimer contribution plus the rank average over sources of log(Z_s Z_t/Z_st), since each constrained edge has only ℓ−1 rather than ℓ available positions. The last correction is <1: Z_s Z_t≤Z(1/8)^2<2 and Z_st≥1. This argument also applies when a window wraps, by relaxing equality of any revisited variables.

The source rank x in bin j has target bin ≥max(0,floor(j+L(c_low−1))). Each bin has at most 1/L+1/m of the rank mass. Sum the upper log D over all bins touching the possible source arc, and log Z over all bins touching the possible singleton arc. All rationals and logs are directed outwards. For the coarse logarithms use (v−v²/2+v³/3)/.69314718≥log₂(1+v), 0≤v<1. The resulting per-site log partition is <.067654. The left Riemann sum for the increasing function 2^x gives h₀(m)≥1/ln2−1/m by comparing upper and lower sums. Thus mean h≤1.5 implies that the per-site mark cost (partition plus cost from Δ_h) is <.239570.

Write ρ for this certified mark cost plus 1/4096, rounded up to six decimals. For ℓ=max(1,ceil(log₃[b·2^73 m^5.132])) we have
     
    log₂ M ≤ 3+log₂(2L)+log₂(ℓ+1)+(.239570)ℓ.

The verifier retains the exact rational guard before rounding ρ. The elementary estimate log₂(ℓ+1)≤13+ℓ/4096 follows by division into blocks of 4096 and log₂(q+1)≤q for integer q≥0. Substitution of the height cap and m≤M gives

    log₂ b ≥ (θ/ρ−5.132) log₂ M − 73 − θ(27+ρ)/ρ .

The coefficient is >1.477122 and the loss is <254 bits.

For the refined bound, use m≥2^40, 0<k/m−θ<10^−8, 32768 bins, λ=95/32 in place of 3, and scalar loss 2^−20ℓ in place of ℓ/4096. Use the smaller banked height power 5.131375 throughout. The code generates a downward interval for 2^(j/L) by iterating the dyadic lower bound to exp(ln2/L) furnished by 1+s+s²/2 with s=.6931471805599/L. For the activity upper bound divide by a *lower* 24th Taylor sum for exp(λ log(2) times that lower site weight); all products are rounded down in the sum. Upper logarithms of site and dimer partition functions use the first seven terms of the alternating log(1+x) series, with the positive powers rounded up and the subtracted powers down. These inequalities preserve the needed directions. The refined phase and log costs are log₂(2L)=16 and log₂(ℓ+1)≤20+ℓ/2^20. The refined cap, power and losses are printed by potential11.py, giving b>2^(−335) M^(3/2). This part uses no new or asymptotic linear-form estimate. Keeping the coarse/small-m cases on that banked estimate, use the new large-m bounds in logthree11.md in the refined near-slope case. For its parameter pairs (μ,c)=(4.120,5528) and (4.1160,55403), as well as (4.115600,3851) with the prime-function bridge, we have E Y<b·2^c m^(1+μ). The denominator exponent becomes θ/ρ−1−μ, and the loss is at most c+1.585(39+ρ)/ρ. The verified losses and exponents imply the stated stronger pair of period powers.

## Other slope and denominator ranges

If m≥2 and m<2^22 (resp. 2^40 for the refined variant), we have E Y<b·2^186 (resp. b·2^279). At any m where k/m≥θ+10^(−5) (resp. +10^(−8)), E Y < b·2^17 (resp. b·2^28), since 2^(k/m)−3≥3 ln(2)(k/m−θ). For all m≥2, h₀(m)≥h₀(2)=(1+sqrt(2))/2: the derivative of (exp(x)−1)/x is positive for x>0. With activity 1/4, unconditional single-site entropy of the marks is bounded by log₂ Z(1/4)+2(1.5−h₀(2))<.94−1/4096. Only the clock cuts, at most 2(ℓ+1), are needed. The same quotient argument now gives an exponent >1.65 with loss <225 bits in the coarse ranges, or <310 bits in the refined ranges.

When m=1 positivity forces k≥2, the base clock is constantly k, and E Y≤1.5b by the mean identity. Activity 1/2 yields per-site entropy ≤log₂ Z(1/2)+1/2<1.22. Choose ℓ=max(1,ceil(log₂(2b)/k)) and use the *forward* word and floor(Y_start/2^(kℓ)) in place of the backward word. No cell bits occur. The entropy bound log₂ M≤2+1.22 [(log₂ b+1)/2+1] gives exponent >1.63 with a loss below eight bits. Together the ranges prove both denominator bounds. Scaling by d gives period bounds for every fixed 3x+d problem in this mean-height regime.

For Δ_h≤1/32 one may use unweighted scalar activity 1/32 and omit the rank partition at all m. The per-site cost is at most log₂ Z(1/32)+5/32. The same overhead of 1/4096 per letter gives θ/ρ−5.132>2.756082 and prefactor loss <201 bits using 2(ℓ+1) cells. This yields the separately buffered b>2^(−202) M^2.75.

## Squared excess and the hierarchical test

Under Q≤.067 we have mean h<1/ln2+2Q<9/5 since U≤U². The all-period information budget in mean11.md applies, without any gcd or span assumption. It gives an N-word of marks costing strictly more than .3086N+1 bits even after the (here smaller) phase-cell cost. For integer cycles 0<k/m−θ<2·10^−9 by the banked minimum-element bound and positive cycle product. The d=1 edges are disjoint as above. Now assign activity t^(U²) at every site with t=.1112. Put z(t)=sum_(e≥0)t^((2^e−1)^2); this is at most 1+t+t^9/(1−t^40). A dimer with the order e_source≤e_target has exact partition (z(t)^2+z(t²))/2 by symmetry, and all other positions may be treated as singletons. With c_m=2−k/m, the N-letter per-site cost bound is

    (1−2c_m)log₂ z(t)+c_m log₂[(z(t)^2+z(t²))/2]+Q log₂(1/t)

plus a one-time correction <1 bit, by the same incidence count. The certified cost is <.307918, a contradiction. Thus Q>.067 for every nontrivial positive integer cycle, including repeated reduced laps. This is stronger than replacing 2^(i/m) by its maximum two in the first-moment theorem.

The geometry needed for higher differences extends to g=1 from the variation estimate above. If Q is bounded, the rank-ordered ordinates lie within O(m) of X·2^(−i/m). At fixed bounded nondegenerate shifts their order-a multiplier has magnitude comparable to m^(−a). In a high slab X≫m^(r+1) the r-level peeling argument therefore again recovers r log₂ m−o(log m) bits; at limited denominators this follows by the same consecutive-spacing comparison on ranks as in Round 7. The new signed mark is W=sum of the signed U taps, since the coefficient-sum-one constant is known. The previous single-time Gibbs ceilings for binary marks cannot be applied to this unbounded integer W.

There is a constraint on how much a *single-time entropy ceiling* for the two- to four-level stencils can improve at the top power slab. For any 0<p<1 there are genuine primitive positive rational 3x+1 masks at near-critical coprime slopes whose local signed stencil laws approach a convolution of n independent signed Bernoulli(p) variables, for n=3,7,13 taps, in the limits m→∞ then D→∞. Construct them along upper convergents k/m by putting one Bernoulli variable on each disjoint d=1 pair and on each singleton and assigning a pair the same bit at both ends. Force the tile at rank zero to zero. The allowed valuations d+e'−e are positive and have total k. Coprimality makes the cyclic word primitive, and positive denominator 2^k−3^m gives an actual positive odd-over-odd rational cycle by iteration. For every fixed stencil with distinct tap offsets in one local rank neighborhood the taps cannot lie in the same pair, because paired ranks differ by order m. In a broad phase cell, the empirical pattern frequency converges to its independent Bernoulli probability: its count has variance O_n(number of ranks), since two translated patterns are independent unless their at most n sampled tiles meet and each tile contains at most two sites. Independent centers at distinct levels then give independent pattern draws. For O(log m) time shifts and O(log m) cells, dropping cells of length below sqrt(m) costs o(m) sites, and Chebyshev plus a union bound gives simultaneous convergence. The two- and three-level product stencils and the cubic Vandermonde have distinct taps outside a set of shifts of probability O(1/D), because each coincidence is a nonidentical affine equality in the independent offsets; conditioning away repeated offsets changes only this error. Marginal entropy is continuous on these bounded supports. The same construction has Q→p. To test a bound assuming Q≤p exactly one can use p−ε then let ε decrease to zero.

At p=.067 the limiting signed entropies with n=3,7,13 are respectively >.868413, 1.423722 and 1.881087 bits. Each exceeds rθ/5.132 at r=2,3,4. Hence a one-time bound obtained solely from Q and legality of the mark mask is already too costly in the top power slab to improve the scalar .067 conclusion via these hierarchical observations. This restriction applies to marginal mark charges derived independently of the archimedean height. These constructed rational rows need not lie in that top slab. Multitime charging, height-conditioned estimates and genuinely integer-specific constraints are not ruled out.
