# An all-period two-cycle classification with growing numbers of intervals

For a positive primitive integer 5x+1 cycle of span at most 2, write s for the number of maximal ordinary rank intervals with e=1, rooting at the minimum. The only cycles in this class satisfying

    s ≤ max(1, M / [13.6 log₂ M])

are the cycles through 1 and 17. This is a restriction on the geometry in rank order, and permits an unbounded number of marked components. The unrestricted finite certificate is used for M below 2^262144. The argument on the large-period side transports the established rank-boundary / common-block mechanism (rStation Papers 22, 24 and Round 6); the numerical multiplier-five classification uses the present finite base and effective logarithmic form.

By the banked Order Theorem, g=1. At m=M≥2^262144 the maximum ordinate satisfies X_max ≤4m/(5Λ) <2^16791 m^15.5902 by the cycle recurrence or geometric sum. Put j=log₂m. Thus log₂ X_max<15.655j. Pick ℓ=ceil(15.655j/2.321); 5^ℓ>X_max and ℓ+1<6.746j. A block of ℓ valuations determines its last odd integer modulo 5^ℓ. The m terminal integers are distinct and in (0,5^ℓ); hence there must be m different blocks.

The rank rotation is addition by a fixed residue modulo m. The marks of a binary mask with s runs change at 2s cyclic cuts. All ℓ+1 mark readings have at most 2s(ℓ+1) cuts in common refinement. The base clock d=(k+r'-r)/m jumps at 0 and k mod m; consecutive translates share one cut, so ℓ base readings add at most ℓ+1 further cuts. Between cuts the valuation factor is constant, because δ=d+e'−e. Consequently m≤(2s+1)(ℓ+1). At j≥262144 this implies s>m/(13.6j), as checked by exact arithmetic at the lower endpoint and monotonicity of 2^j/j. On the lower-period side both surviving masks have exactly one rank interval. There is no one-step positive fixed point for multiplier five, since (2^δ−5)x=1 would require 2^δ=6.
