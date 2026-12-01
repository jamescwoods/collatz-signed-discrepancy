# Effective logarithmic forms in 1, ln 2, ln 3, ln 5

For arbitrary integers p,u,v,w and H=max(|u|,|v|,|w|)≥1, put Ω=p+u ln2+v ln3+w ln5. For every row of the table one has |Ω|>2^(−K) H^(−μ) at all heights. With the same constants, every |k ln2−m ln5| for m≥1 exceeds 2^(−K)m^(−μ).

|μ|K|Input for the least common multiple|
|--:|--:|--|
|14.562|20300|finite ψ sieve and explicit published prime bounds|
|14.5564|1146000|explicit published prime bounds|
|14.5560|11640000|explicit published prime bounds|
|21.106|2450|fully elementary bound proved in logfive11.md|

Luchin, Salikhov and Zolotukhina's Theorem 1, *Chebyshevskii Sbornik* 20(4) (2019), 226–235, gives 14.5640221 for the first form for sufficiently large H. The first seven factors here come from their equation (4). The eighth is 3x−140. The auxiliary polynomial search suggested the weights; the exact certificate needs only their displayed rational values. The stated comparison concerns their named estimate. DOI 10.22405/2226-8383-2019-20-4-226-235.

Use the six factors P in logfive11.md in the same order and append 3x²−242x+4860 and 3x−140. Divide the following numerators by 10⁸ to obtain the weights W:

    (43158103,58022453,37892653,33879177,2035028,1976320,3994,69570).

The consecutive intervals again have endpoints 36,40,45,48. For their log ratios Lᵢ one has Ω=p+ΣAᵢLᵢ where

    A₁=2u+3v+5w, A₂=3u+5v+7w, A₃=2u+3v+4w.

The displayed transformation is invertible over the integers (determinant −1) and Σ|Aᵢ|≤34H. For each n≥1 take an exponent wᵢ either ⌈nWᵢ⌉ or ⌈nWᵢ⌉+1. Choose sᵢ∈{0,1} so (−1)^sᵢ has the sign of Aᵢ when the latter is nonzero. Take the parities of the exponents at 40,45,48 to be respectively s₁+s₂, s₂+s₃, s₃ modulo 2, with all four auxiliary multiplicities even. Then ∏Pᵢ^(wᵢ) has the chosen signs on all three open intervals away from its roots. All its roots are strictly positive, so its x^n-coefficient has strict sign (−1)^(degree−n), and the free parity at 36 makes this sign oppose Ω, chosen either way if Ω=0. Degree≥n follows already from the four endpoint weights. Every rounding perturbation is nonnegative and less than 2.

Write B=Σdeg Pᵢ=10. The certificate verifies ΣWᵢdeg Pᵢ<2 and ΣWᵢ minⱼ(v_p([x^j]Pᵢ)+ej)≥e for (p,e)=(2,4),(3,2),(5,1), so endpoints clear termwise by the proof of logfive11.md. Degree is <2n+2B, so L=lcm(1,…,n+2B) clears the rational part on every interval. With Q=L[x^n]∏Pᵢ^(wᵢ), the signed error E=ΣAᵢL ∫∏Pᵢ^(wᵢ)/x^(n+1) satisfies E=QΩ+N with N integral, including the term −Qp. The signs give E>0 and QΩ≤0, whence N≥1. Thus E<1/2 forces |Ω|>1/(2|Q|). In the homogeneous specialization Ω=k ln2−m ln5, 9/4≤k/m≤7/3 gives Σ|Aᵢ|≤2m≤34m. Outside that wedge |Ω|>m/1000 as in logfive11.md.

Set G=∏|Pᵢ(x)|^(Wᵢ)/x, maximized on [36,48], and C=∏|Pᵢ(−R)|^(Wᵢ)/R for R=262/5. Let F₀ (and Q₀) be the product of max(1,|Pᵢ|)² maximized for each factor on [36,48] (respectively evaluated at −R). Only endpoints, 42 and 121/3 need be checked for F₀. The two additional roots of the new quadratic are (242±√244)/6, both in the integration range. All ten distinct roots are simple before raising factors to powers. As proved in logfive11.md, the nonzero extrema of the profile occur one per gap between roots by strict decrease of x times the logarithmic derivative. The exact Sturm chain on xΣWᵢPᵢ'∏_{s≠i}P_s−∏P_s independently isolates all nine; each interval of width <10⁻¹² avoids both quadratic vertices. The nine certified upper bounds on 10⁹ log₂G are, in order:

    −1973539531, −1956887327, −1956887443, −1956887430, −1965023878,
    −1965846585, −1956887370, −1957065953, −1956887237.

For ψ(x)≤(1+d)x+A define ℓ=(1+d)/ln 2 and c=(2B(1+d)+A)/ln2, so log₂L≤nℓ+c. Set

    h=−max log₂G−ℓ,  j=log₂ C+ℓ,
    U=log₂(34·12 F₀/36),  V=log₂ Q₀.

Then 0<E≤H 2^(c+U−nh) and |Q|≤2^(c+V+nj), by x≥36, lengths ≤12, and alternating coefficients. Choosing n to be the least positive integer with nh≥log₂ H+c+U+2 gives the certified sufficient exponent j/h and loss ceiling 2+c+V+j+(j/h)(c+U+2). For homogeneous forms one can substitute m for H as shown above. The verifier supplies ψ parameters (d,A)=(1/8000,827), (10⁻⁵,1.42620²/[4(d−1.93378·10⁻⁸)]), (10⁻⁶,same expression), or (.1056,0) with the last fully elementary. The respective ceiling losses are 20253,1145147,11638937,2432; the respective exponent upper bounds rounded to eight decimal places are 14.56128913,14.55626797,14.55587514,21.10537137. The companion verifier tests all sixteen choices of interval signs and coefficient orientation at each of n=1,3,5 by exact Fraction integrals and Sturm counts. All 48 interval integrals at n=1 also match independent 32-node composite quadrature with relative discrepancies under 10⁻⁵⁰.

### An eleven-factor refinement

The same proof with B=16 and 15 nonzero profile extrema gives four further all-height pairs (K,μ): (21420,14.5591), (1146200,14.5540), (11638500,14.5537) and the completely elementary (4110,21.094). The smallest exponent before buffering is 14.55360550 rounded up. Use the original six factors, then 3x−140, 55x²−4640x+96768, 7x²−592x+12384, 5x²−424x+8880, and 61x²−5145x+107280. The corresponding numerators of the weights with denominator 10⁹ are (431158357,579503798,378564643,338948002,20837040,20270621,671537,14179,154540,143824,8548). The four endpoint parities and sign argument are unchanged. For each new quadratic the verifier checks that its vertex is inside (36,48), the vertex value is negative, and both endpoint values are positive. Sturm's counts exhaust the 15 gaps between distinct roots. inhom5sharp11.py reruns all directed bounds, the n=1,3,5 checks for every signature, and the 48 independent quadratures for these weights. The rational peak enclosure ceilings and the other raw results are in inhom5sharp11.out.
