# Effective homogeneous form using ten symmetric factors

For every integer k and every m≥1, the absolute value of k ln 2 − m ln 3 exceeds each of
2^(−56000)m^(−4.116), 2^(−211000)m^(−4.1158), 2^(−945000)m^(−4.11574) and 2^(−20776000)m^(−4.11571).
These hold at both signs and have no unspecified onset. BLS Theorem 1 applies more generally to an inhomogeneous form, with published exponent 4.116201 at H≥H₀. The comparison here is restricted to the homogeneous form. The Chebyshev input is the explicit prime bound already checked in Round 10. The refinement uses the full least common multiple.

## Integral

Put t=(x−35)² and D=x(70−x)=1225−t. In the following table each s_i is divided by 10^8 to give its rational weight w_i.

|i|P_i(t)|s_i|
|---|---|---:|
|1|t−49|49888188|
|2|t−25|49964970|
|3|t|49723540|
|4|3t−35|31348|
|5|71t−735|15284|
|6|121t−1225|45390|
|7|113t−1225|156172|
|8|61t²−3066t+25725|34943|
|9|29t−245|101452|
|10|7t²−334t+2695|1885|

The first eight auxiliary factors are equation (7) of Bondareva–Luchin–Salikhov. The last two and the weights here come from minimizing the joint interval and Cauchy-circle estimates under prime-content penalties. Only the displayed rational witness enters the theorem. Set e_i(n) to the least integer ≥n w_i of odd parity for i=1,2 and even parity for all other i. Define R_n=∏P_i(t)^e_i/D^(n+1) and integrate it over [35,40] and [40,42] to obtain ω₁ and ω₂. Then ω₁>0>ω₂ for every positive n. The total t-degree per unit n is ∑ w_i deg P_i=3/2. Rounding contributes less than 2∑ deg P_i=24 extra t-degrees.

## Clearing

Write N_n(x)=∏P_i((x−35)²)^e_i, let p range over 2,3,5,7, let r=(3,1,1,1) and u=(4,1,2,2) in this order. Compute v_ip as the minimum valuation of the coefficients of P_i((p^r X−35)²); this uses only five coefficients per factor. Put V_p=∑e_i v_ip. Thus v_p([x^j]N_n)≥V_p−rj. Use the normalizer
 C = 70 lcm(1,...,n+48) ∏_p p^max(0,u_p n−V_p).
Partial fractions have equal coefficients a_j at x^(−j) and (70−x)^(−j), by reflection. Their expansion at zero is
 a_j = [x^(n+1−j)] N_n(x)/(70−x)^(n+1).
For p=5,7, the term using [x^l]N_n has valuation ≥V_p−l−(n+1)−(n+1−j−l)=V_p−2n−2+j. For p=3, 70 is a unit giving ≥V_3−(n+1−j); for p=2 the analogous lower bound is V_2−(n+1)−3(n+1−j). After multiplication by 70 times the product above, a_j is integral and divisible by every endpoint among 28,30,35,40,42 raised to j−1: the required exponents are 3(j−1), j−1, j−1, j−1 at 2,3,5,7 respectively. Other primes are integral from the Taylor expansion. The polynomial part has integer coefficients by monic division up to sign, and degree < n+48−1 from the total t-degree above. The displayed lcm clears its primitive and all pole primitives. The simple pole primitive is a₁ ln(x/(70−x)). Consequently C a₁, C(ω₁−a₁ ln(4/3)) and C(ω₂−a₁ ln(9/8)) are integers.

## Archimedean and Sturm certificate

For the profile G(t)=D^(−1)∏|P_i(t)|^w_i, original polynomial roots are all real, simple and in [0,49], distinct across factors. The verifier checks this by a rational Sturm chain of their product plus the elementary root bounds for the two quadratics. At a nonroot, zeros of its derivative are exactly zeros of the polynomial
 T(t)=∏P_i(t)[1+(1225−t)∑w_i P'_i(t)/P_i(t)].
The rational Sturm chain checks one in each of the 11 disjoint indicated brackets and none else, then bisects before enclosing the polynomial values. The midpoints times 10^6 are 8386801, 9950024, 10262345, 10298325, 10424126, 10683470, 11252631, 11728947, 37426139, 38880844, 39676226, each initial radius 4 in those units. At zero endpoints the profile vanishes. This gives log₂G<−3.98332555 everywhere and log₂G>−3.9833270 throughout [9.950023,9.950025].

For every actual R_n the derivative away from zeros is treated by replacing 1,w_i with n+1,e_i in the polynomial test. The secular expression then has the form
 n+1−∑_i e_i deg P_i + ∑_r a_r(1225−r)/(t−r),
where the a_r>0 are the exponents of each real root r. It decreases strictly from +∞ to −∞ on every gap between successive roots, so all 11 nonzero physical extrema are accounted for at every n. Root zeros of multiplicity ≥2 are also stationary with value zero. The verifier runs the actual polynomial Sturm chains at n=1,3,5. The upper bound on all true heights for arbitrary n comes from the profile times rounding constants.

The extra powers in each factor lie in [0,2). Their product above on 0≤t≤49 costs less than 2^190, as certified by evaluating quadratic endpoints and vertices. On the stated small subinterval their product is ≥2^(−2). Since dx/dt≥1/14, D≤1225, and ω₁ has constant sign, it follows that
 |ω_i|<2^190 U^n, ω₁>2^(−36)u^n,
with log₂U=−3.98332555 and log₂u=−3.9833270. The upper bound uses interval lengths ≤5 and D≥1176.

At R=25.212 the Cauchy circle |x|=R gives an upper bound for |a₁|. All roots of the numerator as a polynomial in x lie in [28,42]. Pair n roots with n factors of the denominator (70−x): the derivative in cos(arg x) of |x−v|²/|70−x|² has the sign of (70−v)(R²−70v)<0. All unpaired numerator factors take their maximum at −R as well. The one remaining denominator is ≥70−R>1. Thus |a₁|≤2^E B^n where
 log₂B=∑w_i log₂P_i((35+R)²)−log₂(R(70+R))<6.514306312,
 E=2∑ log₂ max(1,P_i((35+R)²))<354.
The event count of numerator factors is at least 3n, so the pairing is available. The arithmetic prime-content rate c is at most ∑ log₂ p max(0,u_p−∑w_i v_ip)<.488590912 bits.

## Global passage

Write Ψ for Chebyshev's second function. Whenever Ψ(z)≤(1+δ)z+A at every positive integer z, we have log₂ C≤C₀+n c₁ with C₀=7+(A+48(1+δ)) log₂(e), c₁=c+(1+δ) log₂(e). For the standalone choices let d=1.93378·10^(−8), take δ>d and A=1.42620²/[4(δ−d)]. This follows from θ_P(z)≤(1+d)z and Ψ(z)−θ_P(z)<1.42620√z, valid respectively for all z≥0 and z>0, by completing the square. The verifier rounds all upper comparisons of log₂(e) upward to 1.442695041.

Let h=−log₂ U−c₁, j=log₂ B+c₁, s=log₂ B−log₂ u, using directed enclosures. If k/m lies outside [25/16,2] use the banked elementary |Λ|>m/128 (lower endpoint follows from 7·3^16>8·2^25 and log x≥1−1/x). Inside, write A'=2k−3m≥m/8 and B'=2m−k≥0. Then A'+B'≤m and Λ=A'ln(4/3)−B'ln(9/8). Take the smallest n≥1 with hn≥log₂m+C₀+191. With C at that n,
 0<F=C(A'ω₁−B'ω₂)<1/2,    F=C a₁ Λ+integer.
If the integer is nonzero, |C a₁ Λ|>1/2; if it is zero, |a₁Λ|≥mω₁/8. Since n≤1+(log₂m+C₀+191)/h, both cases give
 |Λ|>2^(−K)m^(−μ),
 μ=max(j/h,s/h−1),
 K=ceil(max(1+C₀+E+j+(C₀+191)j/h, 39+E+s+(C₀+191)s/h)).
This derivation holds starting at m=1, with no small-m extrapolation. For δ=.00007,.000018,.000004,.0000002 the directed losses before outward rounding are 55403,210499,944587,20775470 bits. The corresponding upper exponents are 4.115958765,4.115771729,4.115721376,4.115707709 rounded up. All claimed exponents and losses use conservative outward rounding.

## Independent audit

Re-expand the numerator in powers of 1225−t and integrate positive powers by the binomial theorem; integrate D^(−j) by its two-term exact rational primitive from Round 9. At n=1,3,5 check that the actual common-log coefficient and both rational parts become integers after normalization. Independently computing both definite integrals at all three n by 64-point Gauss–Legendre quadrature in 180-digit arithmetic gives relative difference below 10^(−70). Quadrature is a diagnostic; only the Sturm and directed algebraic bounds above enter the theorem.

Source: Bondareva, Luchin and Salikhov, Symmetrized polynomials in a problem of estimating of the irrationality measure of number ln 3, Chebyshevskii Sbornik 19:1 (2018), 15–25, https://doi.org/10.22405/2226-8383-2018-19-1-15-25. [Broadbent et al., Cor. 2.1](https://arxiv.org/pdf/2002.11068) and [Rosser–Schoenfeld, Thm. 13 (3.36)](https://doi.org/10.1215/ijm/1255631807) supply the stated prime bounds exclusively.

## Second certified auxiliary profile

A second search with weighted polynomial lattice reduction improves the all-period bounds to
|Λ| > 2^(−78000) m^(−4.1140), or |Λ| > 2^(−3828000) m^(−4.11381).
Using the separate finite prime-sum certificate, the additional lower bound
|Λ| > 2^(−3851) m^(−4.11560) is available. These exponents all concern the homogeneous form.

Use the same construction and parity rounding, with the following replacements, where all weights have denominator 10^8.

|Auxiliary polynomial|Weight numerator|
|---|---:|
|t−49|49796316|
|t−25|49994925|
|t|49660348|
|121t−1225|13107|
|113t−1225|65599|
|61t²−3066t+25725|10150|
|29t−245|93769|
|201t²−7938t+60025|75935|
|361t²−9506t+60025|39545|
|797t²−35770t+300125|62338|

The t-degree per unit n is again 3/2. The total unweighted t-degree is 14, so use n+56 in the lcm. At this profile the 13 Sturm brackets have midpoints (scaled by 10^6) 8390766, 9921279, 10134679, 10391884, 10604433, 10691180, 11000223, 11388522, 15836772, 29293533, 33694721, 38958726, 39636491, each of radius 10 in those units. The lower interval is (10691180±1)·10^(−6) in the first integral. Directed enclosures give log₂U<−3.98052689, log₂u>−3.98052705, log₂B<6.517740675, arithmetic rate c<.484903600, coefficient rounding loss <432 bits, upper integral rounding loss <240 bits and lower integral loss <33 bits. Use C₀=7+[A+56(1+δ)]log₂(e). Replace 190 by 240 and 39 by 36 in the global passage, using the actual directed endpoints in the verifier. All new factor roots are distinct, real and lie in [0,49], so both the stationary interlacing argument and the Cauchy-circle argument apply directly. The three endpoint checks at n=1,3,5, including independent quadrature, pass for this profile as well.

The exact bounds using only the two printed prime-function inequalities are (K,μ)=(77224,4.113982), (378052,4.113838), (3827765,4.113806). With the independently verified finite prime-sum table there are also (3851,4.115600), (5082,4.114701), (7200,4.114401), (8262,4.114251). Every listed pair means |Λ|>2^(−K)m^(−μ) for all m≥1 and all k. All calculations are in logplus11.py and its output. The search used no prime deletion or extrapolation.

### Third profile and the sharpest exponent verified

The same proof using a cubic and a quintic gives the buffered theorem |Λ|>2^(−380000)m^(−4.1137). The exact finite loss at exponent 4.113665 is 379240. A further tradeoff gives loss 3828837 at exponent 4.113632. The following list gives the factors in descending powers and the weight numerators in the same order. The denominator is 10^8.

- (1, -49), 49793294
- (1, -25), 49996324
- (1, 0), 49648058
- (113, -1225), 73104
- (61, -3066, 25725), 4682
- (29, -245), 44719
- (201, -7938, 60025), 66782
- (361, -9506, 60025), 54764
- (797, -35770, 300125), 40713
- (17037, -1013467, 15786575, -73530625), 32423
- (8772985, -717127005, 20644436666, -276995326650, 1776279308125, -4413675765625), 2670

The unweighted total t-degree is 21, and the lcm endpoint is n+84. For the product Q of these factors, rational Sturm variations at 0 and 49 differ by 20, and another full-degree Sturm count on (−1,50] verifies simplicity and reality. The zero at 0 accounts for the other root. All twenty profile extrema are isolated at the centers BR given in loglll11.py using rational brackets of radius 0.008 followed by 30 bisections. Rational Horner interval evaluation of every factor, valid also for the cubic and quintic, gives log₂U<−3.98097090, log₂u>−3.98097093. The lower interval is centered at 9.811031 with radius 10^(−8). The coefficient constant E<658, upper integral rounding loss <389 and lower integral loss <40 enter exactly the same global proof with n+84 instead of n+48. The arithmetic rate c<.485078107 and log₂B<6.518318795. Each stationary point and the additional zero-value stationary points of the rational integral are accounted for at all n by the same strict secular monotonicity, independently checked by Sturm at n=1,3,5. The exact triple and 180-digit independent quadrature tests pass at all three n. The finite ψ certificate additionally gives (K,μ)=(6284,4.114527) and (9463,4.114078).

### Effective bound for the full inhomogeneous form of BLS Theorem 1

For any integers h₀,h₁,h₂ with H=max(|h₁|,|h₂|)≥1,
 |h₀+h₁ ln 2+h₂ ln 3| > 2^(−380000) H^(−4.1137).
The effective pairs (379256,4.113665) and (3828852,4.113632) also hold, directly on the entire height range. This extends the third-profile homogeneous comparison above to the full setting of BLS Theorem 1.

Write A=2h₁+3h₂ and B=h₁+2h₂. By the inverse equations h₁=2A−3B and h₂=−A+2B, H/5≤max(|A|,|B|) and |A|+|B|≤8H. Choose the parity orientation of the auxiliary powers after looking at the signs of A,B. If AB<0, choose the usual first two powers odd, giving ω₁>0>ω₂. If AB≥0, choose ALL auxiliary powers even, giving ω₁>0 and ω₂>0 (one coefficient can vanish). Then
 |Aω₁+Bω₂|=|A||ω₁|+|B||ω₂|.
Besides the lower subinterval of the first integral, use the closed interval 39.033100±10^(−8) in the second. For both, the same directed profile and rounding enclosures give a common lower magnitude 2^(−F₀′)u′^n. Both orientations use the same coefficient and integral upper bounds, since 0≤e_i−nw_i<2. Every content, all-n stationary and exact clearing argument is unaffected. inhom11.py checks the two orientations independently by complete Sturm counts and by the explicitly integrated rational expressions and quadratures at n=1,3,5.

Write Γ=h₀+A ln(4/3)+B ln(9/8). Since Ca₁ is an integer, the quantity C(Aω₁+Bω₂)−Ca₁Γ is an integer for any h₀. Pick the least n≥1 with hn≥log₂ H+C₀+E_U+4, where E_U is the upper integral rounding loss and h is the positive rate defined earlier. Then
 0<|C(Aω₁+Bω₂)|<1/2.
If the integer is nonzero, |Ca₁Γ|>1/2. If it is zero, |a₁Γ|≥(H/5)2^(−F₀′)u′^n. These two estimates and |a₁|≤2^E B₀^n give the preceding bounds by using j/h and (log₂B₀−log₂u′)/h−1 respectively. The exact directed substitutions are recorded in inhom11.out. This proof uses an exponential lower integral estimate for each interval, with no conjectural rational independence at any finite stage.
