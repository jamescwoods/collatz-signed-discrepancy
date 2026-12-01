# A mean discrepancy theorem without a span hypothesis

For every nontrivial primitive positive integer cycle of the odd 3x+1 map put M=odd period, K=total valuations, g=gcd(K,M), m=M/g and k=K/g. Subtract the cyclic minimum from each height m K_j−jk, and write the resulting height as i_j + m e_j, where 0≤i_j<m. Let h_j=2^(i_j/m+e_j), hbar its period mean, h0=m^(-1)Σ_(i=0)^(m−1) 2^(i/m), Δ=hbar−h0, and v=log(g)/log(m). Then at every period, for unbounded excesses and arbitrary g,

    Δ > 0.082 + 0.120 v       (buffered);
    Δ > 0.0831 + 0.1234 v     (tightened certificate).

In particular hbar/h0>1+(ln 2)(0.0831+0.1234v), since h0≤1/ln 2. The finite arithmetic for the information budget and the comparison is in mean11.py. The independent infinite-alphabet pressure computation and a legal comparison process are in transfer11.md and transfer11.py.

## Identities and variation

The reduced clock advances i_(j+1)=(i_j−k) mod m. Every rank occurs exactly g times, so h0=1/[m(2^(1/m)−1)] by geometric summation, and

    Δ = (1/M) Σ_j 2^(i_j/m) (2^e_j−1).

Let Λ=k ln 2−m ln 3 and a=3·2^(−k/m). Multiplying 2^δ x_(j+1)=3x_j+1 by h_(j+1)2^(−δ) gives z_(j+1)=a(z_j+h_j/3) for z_j=h_j x_j. Summing around the cycle gives zbar=hbar/(2^(k/m)−3). For positive cycles a<1, x_j≤z_j, and 2^(k/m)−3=3(exp(Λ/m)−1)≥3Λ/m. Thus xbar≤zbar≤m hbar/(3Λ). Distinct positive odd x_j have sum at least 1+3+...+(2M−1)=M², so M≤xbar. On a negative cycle x_j≤z_j is reversed; the affine recurrence and exact mean identity continue to hold.

In fact a stronger centered total-variation estimate holds on either sign. For weights P_u=(1−a)a^(u−1)/(1−a^M), 1≤u≤M, iterating the recurrence once around the circle gives (1−a)z_j=(a/3)Σ_u P_u h_(j−u). All P_u>0 and sum to 1 even when a>1. Subtracting z_j at the next step gives

    TV(z)=(a/3) Σ_j |Σ_(u<M) P_u (h_j−h_(j−u))|
         ≤ (2a/3)(1−P_M) min_c Σ_j |h_j−c|
         ≤ (2a/3)(1−P_M) M(hbar−1).

The first inequality subtracts c from both ordinates and uses shift invariance of the sum. A median minimizes the absolute-deviation sum; c=hbar gives an alternative and c=1 gives the last inequality because h_j≥1. This proves the requested uncentered bound as well. The cyclic oscillation max z−min z costs at least twice itself in total variation. In particular, for g=1 the uniform error on any rank, |y_i−X2^(−i/m)| with X a reference z and y_i=2^e x, is at most TV(z)/2, without any upper bound on a single e.

## Conditional entropy with an endpoint quotient

Use base-two Shannon entropy. Let J be a uniform phase among the M steps and take the length-ell valuation word ending there. Its valuation sum and the affine iteration fix the last value x_J modulo 3^ell, because the coefficient 2^(valuation sum) is invertible modulo that odd number. x_J is odd, so it is fixed modulo W=2·3^ell. The nonnegative quotient U=floor(x_J/W) together with that word recovers x_J uniquely. Its expectation is at most xbar/W. The Shannon entropy of any nonnegative-integer variable with mean ≤s is bounded by log₂(1+s)+s log₂(1+1/s), via relative entropy with the geometric law (1+s)^(-1)(s/(1+s))^j. In particular small mean U costs only a bounded number of bits. The same residue decoding gives the Markov-subset version if one prefers to discard all U>0.

Set N=ell+1, and partition terminal rank phases i_J/m by the base-clock discontinuities throughout the window and by H equispaced cuts at the terminal time. For d=(k+i'−i)/m and i'=(i−k) mod m, d takes the two integers flanking k/m. The partition for all clocks uses the at most N translates of zero; each lag's normalized phase changes continuously by slope 1 between these cuts. Include the terminal grid cuts, with at most N+H+2 cells, to bound every lag's phase range by 1/H. Then the cell D and the N excesses E determine the valuation word via δ=d+e'−e. Consequently

    H(E | D) ≥ log₂ M − log₂(N+H+2) − H(U).

Here E is a finite variable on a particular cycle even though the proof applies to arbitrary alphabets. Uniform start over all M phases makes the raw occupancy cost per site precisely Δ since all cyclic shifts preserve the uniform distribution.

## All-period bounds for this information budget

For a nontrivial positive integer cycle the inherited all-start verification implies x_min>285820186. The elementary cycle product gives x_min≤m/(3Λ) and θ=log₂3<k/m<θ+2·10^−9. The same finite height bound excludes m<2^14 independently of g and span. All later uses of old bounds refer to this reduced period, with no assertion of rank uniqueness across separate laps.

Assume hbar≤3. The budget is uniform over all such cycles. Use the following lengths.

* For 2^14≤m<2^20, the reduced-height cutoff and the directed enclosure of θ in tables9.py leave 558 possible (m,k). For k≥ceil(mθ)+1 the same x_min bound already excludes the row. For each remaining row its old ell_0 satisfies 2·3^ell_0 > m/(.69 times the tabulated lower bound on k−mθ). Since hbar≤3 and ln 2>.69 this exceeds xbar. In the following middle range the 102 contiguous continued-fraction rows from j=20 to 262144 have 2·3^ell_0>8·2^u Q and m<2^u, |mθ−k|≥1/(2Q); hence the same conclusion holds. Choose ell=ell_0+1, so E U<1/3. The geometric comparison at s=1/3 costs less than 1.082 bits. With H=64 cuts, the exact minimum surpluses in log₂m−log₂(N+66)−1.082−(.314N+1) are at least .085 and 1.255 bits respectively. If hbar≤9/5 then E U<1/5, the quotient costs <.8 bits, and the stronger entropy .32N+1 holds with additional margins .225 and 1.345 bits. Each finite transcript row is reconstructed in the prior verification.
* Let j=floor(log₂m)≥262144. The inherited all-m bound Λ>2^(-73) m^(-168746/40845) gives xbar<m^5.132 when hbar≤3. Set ell=ceil(5.132(j+1)/1.5849625)+1, N=ell+1 and H=16384. Then W>6 xbar, the quotient again costs <.8 bits, N≤5.132(j+1)/1.5849625+3, and N+16386<4j. The last bound follows by dividing by j and checking its decreasing right-to-left ratio at j=262144. The ratios log₂(4j)/j, N_upper/j and the constant losses divided by j all decrease thereafter. At that first j, the lower bound on log₂m−log₂(N+16386)−.8−(.3088N+1) exceeds 9.501 bits as an outward-rounded certificate (and exceeds 179.263 bits at .3086).

Writing r=.314 or .3088 respectively, it follows that H(E | D)>r N+1+log₂ g and even log₂ m/N>r. In particular H(E|D)>r(1+v)N+1. The latter fact is important for unrestricted gcd.

## Positive height bootstrap and the pressure contradiction

Suppose Δ≤A+Lv for one of (A,L)=(.082,.120), (.083,.123), or (.0831,.1234). We show first that hbar≤3, so that the previous budget applies. Since h0≤1/ln 2<1.45, hbar≤1.45+A+Lv. For v≥10 the last upper bound is at most 2^(v/2), by value and derivative at 10 and convexity. From M≤m hbar/(3Λ) and the all-m bound,

    v ≤ 168746/40845 + [73+log₂(hbar/3)] / log₂ m
      ≤ 168746/40845 + 73/14 + v/28.

At v=10 the right side is already strictly below 10, and its slope is less than 1. Hence v<10, so hbar≤1.45+.0831+10·.1234<3.

The uniform, position-sensitive transfer lemma in transfer11.md at λ=5/2 proves, with no restriction on e_j,

    H(E | D) < [ .100970 + (5/2)·2^(1/H)·Δ ] N + .291 .

Indeed, for any possible actual terminal phase in the cell choose the round-the-circle Gibbs trial for that phase's exact clocks. All clocks are common within the cell. At every lag the trial cost 2^(phase)(2^e−1) is within a factor 2^(1/H) of the actual cost. Average the logarithmic normalizer over an independent true phase from the same cell and then over the cells; this recovers the uniform discrete rank mean of the log normalizer. The unbounded-alphabet truncation, legality constraints, finite-m rotation guard, and one-time rather than per-block seam penalty are proved there. Comparing the bounds, it suffices to have

    r > .100970 + (5/2)·2^(1/H)·A,       r > (5/2)·2^(1/H)·L.

Both are checked with 2^(1/64)<1.011 and 2^(1/16384)<1.000043 by positive integer powers. For (.0831,.1234) the two slack amounts in millionths of bits per site exceed (2994,2106) at finite m and (71,286) on the tail. The buffered (.082,.120) has (5775,10700) and (2621,8587) even with the weaker large-m r=.3086. Since .291<1 there is also a fixed boundary margin. This contradiction proves the claims. All bounds refer to genuine positive integer cycles; the pressure comparison process alone does not encode integer cycles.
