# Centered total variation without a span bound

For a signed q-cycle (q positive odd, q≥3) use the definitions a=q·2^(−k/m), h, z, and Δ from the paper. Write R=q·TV(z)/(aM). The following is unconditional for both signs:

    R ≤ 2Δ + 2 h_0(m)(3−2√2).

For a nontrivial positive integer 3x+1 cycle one has the much tighter two-sided statement

    |R−I| < 2Δ + .00047,
    I = 2[B log₂ B − B(B−1)] = .2483493678..., B=1/ln2.

In particular R < 2Δ+.24882. This centering controls variation even when a single extremely large lifted rank is allowed.

**Global identity.** Solve the recurrence z_next=a(z+h/q) in its contracting time direction. With K a convolution by positive weights of total mass one, the result is R=mean |h−Kh|. If a<1 the weights are (1−a)a^(s−1) at predecessor s≥1. If a>1 the weights are (1−1/a)a^(−s) at successor s≥0. Indeed the convolution equals q(1−a)z/a in both cases. Put v_j=2^(i_j/m), u_j=h_j−v_j≥0. Uniformly counting cycle positions gives mean u=Δ and mean Ku=Δ, so |R−mean |v−Kv||≤2Δ. For a translation by r ranks, direct summation over the r wrapped terms and the m−r nonwrapped ones yields mean |v_j−v_(j−s)|=2h_0(m)[3−2^(r/m)−2^(1−r/m)] (r the reduced shift mod m). Since the two powers have product two, each mean is ≤2h_0(m)(3−2√2). Convexity of the absolute value proves the first bound. Multiplicity of ranks cancels.

**Positive integer refinement.** Here m≥16384, x_min>285820186, λ=−ln a=(1/M)∑ ln(1+1/(3x_j))<1/(3x_min). Thus k/m differs from p/L=24727/15601 by less than 4·10⁻⁹; variation11.py also uses the slightly sharper directed difference u in its stated .00047 bound. Average the function 2^x on [0,1) over any consecutive L actual phases, comparing with the rational rotation p/L from the same initial point. After t<L steps on the universal cover their difference in phase is at most ε=L u. The rational sample comprises an evenly spaced grid with arbitrary offset because gcd(p,L)=1. Its mean differs from B=∫2^x dx by at most 1/L by monotonicity on [0,1]. At most a fraction 2ε+2/L of that grid is within ε of a wrap. The remaining points stay in the same unit interval, giving error ≤(2ln2)ε; at the possible wraps the error is at most one. This gives error ≤3/L+3.4ε for every block in either rotation direction.

Within any length-L block geometric weights have largest-to-smallest ratio ≤exp(Lλ). Reweighting changes a mean of values in [1,2] by at most exp(Lλ)−1 ≤ 2L/(3x_min), using convexity and Lλ<1. The weighted infinite-mean Kv is a convex mixture over contiguous blocks, so the same uniform error bounds |Kv_j−B|. Also the rank average mean |v_j−B| differs from its continuum integral by at most 1/m, since the total variation of |2^x−B| on [0,1] equals one and the grid contains exactly one rank per partition interval. The integral is the stated I, integrating separately at x=log₂ B. The total error 3/L+3.4ε+2L/(3x_min)+1/16384 is rigorously below .00047. The verifier checks both directed approximations to I, grid wrap counts and all required path controls of both signs. The positive integer refinement uses the inherited minimum element bound only on positive integers; it is not imposed on the rational controls.

**Complementary lower bound for every span.** In the same positive integer case, R>.17209 hbar (a buffered value is .172). Let t=1/9 and L_t(d)=|d|−t d. Its Lipschitz constant is 1+t and E L_t(h−Kh)=R because Kh has the same mean as h. For any c>0, letting x be the fractional part of i/m−log₂c gives
     
    L_t(h−c) ≥ c U_t(x),  U_t(x)=min{(1−t)(2^x−1),(1+t)(1−2^(x−1))}.

Indeed, allowing every integral lift of i/m puts h/c in the geometric grid 2^(x+Z). Its two members bracketing one suffice for the minimum. U_t extends periodically and is 1-Lipschitz in the circle metric: the two crossing branches meet at w=log₂(4/(3−t)), and their largest derivative magnitudes on their active branches are bounded by max((1−t)4/(3−t),1+t)ln2<1. Direct integration over [0,w] and [w,1] gives J_t=1+t−2w: the integrated exponential terms cancel since (3−t)2^w=4. The continuous average favors t=3−2/ln2; the rational t=1/9 already gives J_t>.17214054.

For any starting position j and fixed offset, the L-term phase average of U_t is at least J_t−1/(4L)−(L−1)u/2, with L=15601 and u the preceding bound on |k/m−24727/L|. The rational rotation visits all L equally spaced points; its error from the integral is at most the mean distance to the nearest such point, 1/(4L), by partition into their centered arcs. Replacing rational steps with the actual steps changes term s by at most s u, including wraps by periodicity. The estimate is uniform in offset. Write c_j=(Kh)_j>0 and note c_(j+1)−c_j=(1−a)(h_j−c_j) directly from the convolution recurrence. Freeze c=c_j over s=0,...,L−1 and average the preceding inequality over j. Changing from c_j to c_(j+s) costs at most (1+t)E|c_(j+s)−c_j|≤(1+t)s(1−a)R, telescoping. Thus

    R [1 + (1+t)(L−1)(1−a)/2] ≥ hbar [J_t−1/(4L)−(L−1)u/2].

Here 1−a<1/(3x_min). The exact directed lower bound for the quotient exceeds .172096, proving the assertion. This supplies a positive amount of normed total variation proportional to the mean at arbitrary span; combining it with the upper bound R<2Δ+.24882 does not improve the transfer theorem for Δ.
