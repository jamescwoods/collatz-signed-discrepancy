# Effective two-time upper bound on the 5.132 height cap

Assume the four-level bound X≤m^p*, p*=5.132, for every m≥2^262144 in question and use the Round 8 integer order theorem. This gives m=M and e=0 at the minimum root. The finite intermediate certificates at widths ≤1.43 are in slab9.py; the following proves all-period width >1.4274 using β=4274/10000. All α coefficients below are per odd step in bits.

For r=3,4 the activated full or partial range has X≥m². The banked height bound x_max≤2^Span/(2^(k/m)−3) and X≤x_max imply 0<k/m−θ≤log₂(1+4/(3X))<2/m². The final strict inequality uses ln2>2/3. Write c_m=2−k/m, a_m=2k/m−3. Relative to θ, the errors in c_m,a_m are <2/m² and <4/m². The strict-interval matching in entropy9.md gives, before trimming, at least (β−c)m−4 ranks for a lag-one pair at each t≤ell−2, and at least (a−β+c)m−4 ranks for a lag-two pair at each t≤ell−3. Indeed for an open interval a lattice of step 1/m contributes at least its width times m minus 1, and both endpoint slope errors in the longer expression are <6/m²; the boundary guard 4 is ample. Formulae use only B=β, so the actual occupied ranks can be arbitrary.

Introduce cuts at all matching boundaries and their translates at each backward time into the common phase cells. The original ≤4(ell+1) cells plus at most eight extra per time are bounded by 12(ell+1). The usual trimming drops at most 4w per cell, w=4·32768, including cells that disappear. Thus N≥ηm, η=1−2^−30, by the exact integer comparison in pairslab9.py. For any fixed permitted time, after trimming its paired starting ranks have mass at least f_j=original limiting pair density minus (1−η)−2^−60, since 4/m<2^−60. Each density estimate is used ell−1 or ell−2 times. The total upper entropy therefore has bound ell·A_r+2(δ_1+δ_2), with

    A_r= β h_r/η − f_1 δ_1 − f_2 δ_2   (r=3,4),
    A_2= β h_2/η;   A_1=β.

Here h_r is the upward rounded *finite*-sampling Gibbs entropy used in slab9.py. Its moment contribution can be summed over all untrimmed eligible ranks regardless of pairing, while subtraction of the positive discounts uses the retained incidence measures. The discounts from entropy9.py are independent of the variance guard, depending only on the same finite-support Gibbs trial t as the single-symbol h_r. For the height range using r=1 use the single-factor bound with its ell+1 positions. For r=2 there is no paired saving.

The entropy lower bound and archimedean recovery remain the Round 8 finite full/partial estimates. Set j=floor(log₂ m), j*=262144. In each slab X≤2^c m^p, take ell≤(p(j+1)+c+r+2)/θ₀+1, θ₀=792481/500000. Define t=ceil(log₂(128j*)). Exact comparison gives 12(ell+1)<128j and log₂(128j)≤tj/j* for every j≥j*. For r≥2 the full contradiction margin at j* is at least

    r(j*−1−t)−ceil(log₂ F_r)−ell A_r−2(δ_1+δ_2),

where F_r=prod_{a<r−1}(1+2^(a+6)w^(a+1)). For a partial slab deduct 2r+1+(r+1−p)(j*+1) and apply the same sum at both p-endpoints; pick c=2r+1 to cover the transition immediately above m^(r+1). These bounds on 1- and 2-step spill and all other bounded losses remain valid after scaling the j* margins by j/j* at j≥j*. The r=1 bound uses j*−t−A_1(ell+1). The switches 1+r A_(r+1)/A_r and the upper power caps are computed as exact fractions. Calculating the same comparisons at β=.4274, p*=5.132 gives 167 bits of minimum surplus. The script also reports the exploratory grid with the tighter β=.42746 and 32 bits left. For p*=5.142, β=.4265 has >100 bits. Use the cap actually established independently.
