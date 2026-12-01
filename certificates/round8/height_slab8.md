# Reduced-period entropy certificate at span 4/3

Let m be the reduced period and suppose m ≥ 2^262144. Write j = floor(log₂ m), j₀ = 262144, D = 32768, width w = 4D, J = 16384, η = 1 − 2^−20 and θ₀ = 792481/500000 < log₂ 3. For any possible height X in the positive integer cycle we derive a contradiction through X ≤ 2^1024 m^9.16. The effective height bound X < m^8.79 lies within this range and only uses the beginning of the final partial eight-level slab. No lower bound on the unreduced period is used.

## What changes on the centered lap

At each past time t, reading the m terminal representatives of the centered lap at time −t still yields exactly one state of each reduced rank. Its lift bit is therefore a single binary function of this time's rank. Its support lies in the possibly eligible arc {0,…,floor(m/3)}. Time t may have a different mask from time t+1. The ternary signed-sum encoding and finite-interval variance bound use only one mask at a time. The phase cells depend only on the clock and this common eligibility arc. The fraction of possible eligible ranks is at most β = 1/3 + 2^−40. A wrap at the end of the centered lap is immaterial: the shifted lifted mask need not equal the terminal lap's mask even when its reduced rank does. The geometric approximation to y is used only on terminal representatives, not along the backward word.

## Explicit entropy margins

Use Round 7's finite-interval and peeling inequalities with m substituted for M. Set C_r=2^(2r+1), D'=w and T ≤ 4(ℓ+1) for the number of cells. For the ternary precision choose the least ℓ such that 3^ℓ > 2^(r+1)(X+m/2). For the special single-factor row one can choose the least ℓ satisfying 2⋅3^ℓ > X+m/2, or use the larger general ℓ. Each chosen representative has a distinct odd integer ordinate, and two equal valuation factors would force the terminal ordinates to differ by a nonzero multiple of 2⋅3^ℓ. Here X+m/2 is a common terminal bound, including the small-height case X<m. Represent that factor by its base itinerary, eligible bits and final lift bit, as in the single-factor argument. No probability independence across times is needed.

For an upper height cap X ≤ 2^c m^p with p≥3 and c≥0 put

    R(p,c,r) = [p + (p+c+r+2+θ₀)/j₀]/θ₀.

Then ℓ ≤ Rj. Indeed 2^(r+1)(X+m/2) ≤ 2^(r+2) 2^c m^p, and log₂ m < j+1. The ceiling and use of θ₀ account for the extra unit. All rows satisfy T ≤ 40j. Discard the last (r−1)w sites of each cell, and discard cells with size below (1+J)(r−1)w. This loses at most (1+J)7w⋅40j ≤ (1−η)2^j ranks in total. The last inequality follows at j₀ by an exact integer check and thereafter by monotonicity of 2^j/j. Thus N ≥ ηm > m/2 and n/n'≤1+1/J in every retained cell.

Let t=ceil(log₂(40j₀)). For j ≥ j₀, log₂ T ≤ tj/j₀, since log₂(40j)/j decreases. At r≥2 set F_r=∏_{m'=0}^{r-2}(1+2^(m'+6)w^(m'+1)), and let h_r be Round 7's guarded jitter entropy cost. The script sets w₀=1; for each degree m' uses the minimum among products of the ordinary determinant costs t! D^t/(D)_t of order t(t−1)/2 and signed determinant costs 2^t t! D/(D−t²) of order t². It additionally allows one independent degree-six G₂ block of cost 12(D+11)/(D−6). At orders ≤7 this includes any combination needed here. With U=[1+(1+1/J)∑_{1≤m'<r}w_m']/4, h_r rounds 0.5 log₂[2πe(U+1/12)] upwards to a rational thousandth. The script checks π<355/113 and e<2.71829 by convergent series. For r=1 use the distinct single-factor bound directly.

Define the following lower bounds on the contradiction entropy gaps at j₀:

    r=1: j₀ − t − β(Rj₀+1).
    r≥2 full: r(j₀−1−t) − ceil(log₂ F_r) − β R j₀ h_r/η.

Geometric distinctness and fiber bounds require X≥C_r m^(r+1) in a full row with r≥2. A partial r-level row spans X≥m^p with r ≤ p ≤ r+1 and X≥C_(r−1)m^r. Levels 0 through r−2 then allow the usual F_r bound. The order r−1 term itself is within 2^(r−2)m of its fixed-sign geometric model. Its model spacing is at least X/(2^(r+1)m^r) as the (nonzero integer) spacing factors all have magnitude ≥1. A specified final value leaves at most 1+2^(2r)m^(r+1)/X candidate centers; the geometric model is monotone even though the actual level may fail to be. Subtract

    2r+1 + (r+1−p)(j₀+1)

from the full-row gap. The tail size for decoding earlier levels uses 2^(r−2)m ≤ X(w/m)^(r−1), which also follows from X≥ C_(r−1)m^r. In each partial subinterval take p=min(log_m X,r+1) and the same exponent p for both the lower and upper bound, with c=2r+1 to accommodate the short interval above m^(r+1). The displayed gap is affine in p, so both endpoints suffice. Every positive bound at j₀ scales at least by j/j₀ (constant costs do not increase and the partial penalty at j is ≤ j/j₀ times the displayed deduction).

The 12 rational endpoint comparisons appear in height_affine8.out. The optional final full r=8 row through 2^1024 m^9.16 has margin greater than 1,750 bits. Using the independently established X<m^8.79, that full row disappears and the partial r=8 row has c=0 and ends at p=8.79. The smallest margin in this application exceeds 21,286 bits at the full r=7 threshold. The separate fine-grid file height_slab8.out gives 116 corroborating rows. All comparisons in both Python scripts are exact rational arithmetic.

For 14 ≤ j < 262144 the existing verified continued-fraction rows in cf7.out still suffice when rank zero is eligible on the lifted rows. For each one check exactly

    12(ℓ+1) < 2^j,
    [3(ℓ+1)]^12 2^[4(ℓ+1)+1] < 2^(12j).

The first bounds the extra rank's entropy charge by 1/12 bit, the second contradicts the single-factor entropy bound after that charge. The first and last of the 108 contiguous bands are (j,u,ℓ)=(14,15,21) and (244422,262144,330793).
