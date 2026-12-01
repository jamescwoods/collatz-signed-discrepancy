# Removing the prefactor loss in the homogeneous theorem

Put c=ln(4/3). The largest possible uniform prefactor in |k ln 2−m ln 3|≥c m^(−ν) is c, for any exponent ν, by taking (m,k)=(1,2). We obtain that prefactor with equality only at (1,2). To get the exact admissible ν, combine the last certified bridge endpoint J and a row (K,μ) of logplus11 or loglll11. Every ν≥max(4,μ+K/J) suffices.

First, m=1 has unique nearest k=2 since ln(3/2)>ln(4/3). For each 2≤m<2^14, enclose ln2 and ln3 using the 112-bit rational endpoints from the displayed atanh series in cf7.py. The lower and upper rational quotients m ln3/ln2 have the same floor, say d. The verifier takes the smaller directed lower bound for m ln3−d ln2 and (d+1)ln2−m ln3, multiplies it by m^4 and checks that it exceeds the directed upper bound for c. These are the only two adjacent possible minimizers for each m.

On each certified range 2^j≤m≤2^u the certificate gives a reduced p/q with q>2^u and 2^(u+1)|q log₂3−p|<1. Hence qk−mp is a nonzero integer; for every k, q|k−m log₂3| ≥ |qk−mp|−m|q log₂3−p|>1/2. The bit length of q on every range is ≤4j, so q<m^4 and m^4|k ln2−m ln3|>ln2/2>c. This is exhaustive through 2^J. All Round 7 CF rows are checked by their exact rational verifier. The extended rows use directed MPFR and verify the reduced numerators and denominators by integer cross multiplication.

For m≥2^J, the all-m bound 2^(−K)m^(−μ) is at least m^(−ν) when (ν−μ)J≥K. Since c<1, this last inequality suffices and gives strictness throughout the tail. Both signs and every k are covered. The table logpref11.out records the final J, finite checks and margins. The 4.11436 row uses (K, μ)=(9463,4.114077271) of the third integral with the finite prime-sum certificate at d=8000.

### Sharper tail-only Chebyshev estimate

For every x≥16,000,000 one has Ψ(x)≤(1+1/6700)x−427. psitail11.py bounds Ψ at the left endpoint and at every prime-power jump through 2^27, using exact fixed-point upper logarithms. Beyond 2^27 the audited printed inequalities give Ψ(x)−x≤d x+1.42620√x with d=1.93378·10^(−8). For a negative intercept the endpoint test must include it: (1/6700−d)·2^27−427≥1.42620√(2^27), and the difference divided by x is nondecreasing there (the left is 1/6700−d−427/x, the right 1.42620/√x). This proves the displayed tail inequality.

Choose the Padé n by its original rule. For log₂m≥2^25 the directed h,C₀ imply h·16,000,000 < 2^25+C₀+390, hence n>16,000,000 even with the negative intercept. In forming C₀ multiply negative terms by a lower enclosure for log₂(e), namely 1/.69314718057, to retain upper directed rounding. The same cleared integral gives K=211, μ≤4.114164435. Combining this with the certified 2^25 CF bridge gives
 |k ln2−m ln3|≥ln(4/3)m^(−4.11418),
with strict inequality except at (m,k)=(1,2). The final tail has 311 whole bits of margin; exponent 4.1142 has 982. The exact checks are in tailprefix11.py.
