# An effective homogeneous two-logarithm bound for 2 and 5

For integers k and m with m at least 1, write Λ = k ln 2 − m ln 5. Then

    |Λ| > max(2^(-3728) m^(-14.6984), 2^(-16791) m^(-14.5902)).

The polynomial factors below are a subset of the basis of M. Yu. Luchin, V. Kh. Salikhov and E. S. Zolotukhina, Chebyshevskii Sbornik 20(4) (2019), 226–235, DOI 10.22405/2226-8383-2019-20-4-226-235. Their Theorem 1 concerns simultaneous approximation of 1, ln 2, ln 3, ln 5. The proof below derives the stated constants directly. Its only prime estimate is the explicit prime-sum envelope certified by psi11.py and the accompanying discussion of Broadbent et al. Corollary 2.1 and Rosser–Schoenfeld (3.36).

## Integral and arithmetic

Let x run along consecutive intervals with endpoints 36, 40, 45, 48. Write P for the list of six polynomials

    x−36, x−40, x−45, x−48, 2x−75, x²−84x+1740.

Choose either parameter row in the table. Here t and A certify ψ(u)≤(1+1/t)u+A for every integer u≥1, where ψ(u)=ln lcm(1,…,u).

|a|multiplicities W|t|A|
|--:|--|--:|--:|
|100|(43,58,38,34,2,2)|1000|114|
|1000|(431,580,379,339,20,21)|4000|396|

We may restrict attention to 9/4≤k/m≤7/3. Outside this interval |Λ|>m/1000 by 5⁴/2⁹=625/512 and 2⁷/5³=128/125, using ln(1+s)≥s/(1+s). Inside it let L₁,L₂,L₃ denote the real logarithms of the three successive endpoint ratios. Direct expansion gives

    Λ = (2k−5m)L₁ + (3k−7m)L₂ + (2k−4m)L₃.

The three coefficients have signs −, nonpositive, + and sum of absolute values 8m−3k≤2m. For n≥1 set z=an, take multiplicities wᵢ=nWᵢ+uᵢ with uᵢ equal to 0 or 1, and put Pₙ=∏Pᵢ^(wᵢ), d=deg Pₙ and cⱼ=[x^j]Pₙ. Choose the multiplicities of x−40, x−45, x−48, 2x−75 and the quadratic to have parities even, odd, even, even, even. Then Pₙ has signs −,−,+ on the interiors of the three intervals, up to its finitely many zeroes. The quadratic has positive roots 42±√24. All factors split into positive real roots with positive leading coefficients, so every coefficient cⱼ has strict sign (−1)^(d−j). The remaining free u at x−36 chooses c_z to have sign opposite Λ. Unique factorization gives Λ≠0.

Set L=lcm(1,…,z). Both parameter rows satisfy d≤2z because the uncorrected degree grows by at most 2a−8 per unit n and the corrections add at most seven. To verify integrality at each endpoint y, take (p,e)=(2,4),(3,2),(5,1). The inequalities

    Σᵢ Wᵢ minⱼ(v_p([x^j]Pᵢ)+ej) ≥ ea

hold for both rows by the six explicit factors. Thus each coefficient of Pₙ(p^e x) is divisible by p^(ez) and v_p(cⱼ)≥e(z−j) for j<z. Every endpoint divides 2⁴3²5, so y^(z−j) divides cⱼ for j<z. Since 0<|j−z|≤z for every j≠z, integrating L Pₙ(x)/x^(z+1) over interval i gives Q Lᵢ + Jᵢ with Q=L c_z and Jᵢ an integer. Write E for their linear combination with weights 2k−5m, 3k−7m, 2k−4m. Hence E=QΛ+N with N integral. The signs imply E>0 and QΛ<0, so N≥1. If E<1/2 then |Λ|>1/(2|Q|).

## Uniform real and coefficient estimates

Use G=∏|Pᵢ(x)|^(Wᵢ)/x^a on [36,48] and R=262/5. Take B=∏|Pᵢ(−R)|^(Wᵢ)/R^a. If F₀ is the product over i of max(1, max_{36≤x≤48}|Pᵢ(x)|), and Q₀ is the product of max(1,|Pᵢ(−R)|), then

    E ≤ m (2·12/36) F₀ L (max G)^n,
    |Q| ≤ L Q₀ B^n.

The first inequality uses x≥36 and each interval length at most 12. The second follows from |c_z|R^z≤|Pₙ(−R)| as the coefficients alternate strictly in sign. F₀ only needs x=36,42,48. Clearing the logarithmic derivative of G gives the explicit polynomial −a∏Pᵢ+xΣWᵢPᵢ'∏_{h≠i}P_h. Sturm counts six nonzero stationary points inside [36,48], exactly one in each of the six intervals formed by the separators 36, 37.101, 37.5, 40, 45, 46.899, 48. Every stationary root of the original numerator has G=0. The full set of distinct roots is 36,42−√24,37.5,40,45,42+√24,48. Uniformly over n and all actual corrections the number of nonzero extrema is also six. Indeed x times the logarithmic derivative of the integrand equals Σξ bξ x/(x−ξ)−(an+1), summing over the seven distinct positive roots with multiplicities. Its derivative is strictly negative on every gap, with limits +∞,−∞ at the left and right edges. The verifier includes separate Sturm counts for all actual n=1,3,5. On each rational isolator of the profile the factors are monotone and x stays positive, allowing outward endpoint estimates for the six peaks. Below are the certified upper bounds for 100 log₂ G at the six peaks.

|a|six ceilings in increasing x|h|j|
|--:|--|--:|--:|
|100|−19697, −19532, −19534, −19683, −19602, −19638|50.9144|748.3556|
|1000|−197565, −195827, −195633, −196444, −195682, −196022|513.2767|7488.802|

Here h rounds −log₂(max G)−a(1+1/t)/ln 2 downward; j rounds log₂ B+a(1+1/t)/ln 2 upward. Both inequalities are certified using rational bounds for logarithms. Set c=A/ln2 (using the certified lower bound ln2>0.6931471805599453 for upper bounds), and let e₀=c+log₂(2·12F₀/36)+2. Choose n as the least positive integer with hn≥log₂ m+e₀. Then E≤1/4. Moreover n<(log₂ m+e₀)/h+1 since the argument on the right of the ceiling is positive. The coefficient bound gives |Λ|>2^(−P) m^(−j/h) with

    P = 2 + c + log₂ Q₀ + j + (j/h)e₀.

Rounding P and j/h upwards yields the theorem. Every n is usable, so no finite-denominator threshold enters this bound. The direct finite continued-fraction checks for 5x+1 periods are independent of this derivation.

## Checks and scope

For both signs and all n=1,3,5 in both parameter rows, logfive11.py computes all coefficients by exact integer arithmetic from (∏Pᵢ)Pₙ'=Pₙ Σᵢ wᵢPᵢ'∏_{h≠i}P_h. It evaluates all three cleared rational parts exactly, with a separate fractions.Fraction evaluation, and checks the sign of Q. For n=1 the direct factorized integral on all three intervals has a composite 32-node Gauss–Legendre check against the rational part plus logarithm; all twelve checks give relative error below 10⁻⁴⁷. This numerical check is independent of the extremum bounds. The first parameter row reduces the prefactor, while the second improves the polynomial exponent. Neither of these estimates on its own provides a 5x+1 cycle classification.

## A global constant of 1/5

With the independent 5x+1 continued-fraction certificate in fivecycle11.py, every m≥1 and integer k satisfies

    |k ln 2−m ln 5| > (1/5)m^(−14.655).

For 1≤m<2^18, exact dyadic enclosures certify the stronger lower bound (1/5)m^(−4). For the intermediate slabs 2^j≤m≤2^u, 18≤j<u≤262144, fivecycle11.cf_check() produces coprime p,q with q>2^u and |qθ−p|<1/(2·2^u) for θ=log₂ 5. The nonzero integer qk−mp gives |k−mθ|>1/(2q). That same certificate proves (4(ℓ+1))²⁰ 2^(3ℓ)<2^(20j), with 5^ℓ>2^(u+3)q. Thus ℓ<20j/3 and log₂ q < ((20/3)·2.322−1)j−3 < 14.655j−3. For log₂m≥262144 the preceding integral theorem suffices because (14.655−14.5902)262144>16791. The finite part and both constant conversions are checked by logfive11.large_prefactor().

## Fully elementary version

Without any published prime-distribution or logarithmic-form inequality, one has, for all m≥1 and integer k,

    |k ln 2−m ln 5| > max(2^(−1319)m^(−21.3111), 2^(−8192)m^(−21.1488)).

In particular the same finite CF bridge gives |Λ|>(1/5)m^(−21.19). We supply the elementary Chebyshev bound underneath this variant. Define L(y)=ln(floor(y)!) and

    F(x)=L(x)−L(x/2)−L(x/3)−L(x/5)+L(x/30).

Define f(t)=⌊t⌋−⌊t/2⌋−⌊t/3⌋−⌊t/5⌋+⌊t/30⌋. Its period is 30 since 1−1/2−1/3−1/5+1/30=0. Checking the 30 integer parts shows f(t)∈{0,1}, with f(t)=1 on 1≤t<6. Counting the multiples of each prime power in each factorial gives F(x)=Σ_{p^j≤x} f(x/p^j) ln p. Hence ψ(x)−ψ(x/6)≤F(x).

For y≥1, comparison of ln⌊y⌋! with the integral of ln t on [1,⌊y⌋] gives |L(y)−(y ln y−y)|≤1+ln(1+y). Indeed the sum up to the integer endpoint lies between the integral and the integral plus ln⌊y⌋, and displacement to the real endpoint changes y ln y−y by at most ln y. The same bound holds for 0≤y≤1 since 0≤y−y ln y≤1, with the convention 0 ln 0=0. Therefore F(x)≤a₀x+5(1+ln(1+x)), where a₀=ln(2)/2+ln(3)/3+ln(5)/5−ln(30)/30. Sum over x, x/6, … while the argument is at least 1. Using ln6>1 and ln(1+x)≤1+ln x for x≥1 yields

    ψ(x) ≤ (6/5)a₀ x + 5(2+ln x)(1+ln x).

The rational logarithm checks give (6/5)a₀<1.10557. At x=2^27 the error divided by x is ≤5·21·20/2^27<.00003, and (2+u)(1+u)exp(−u) decreases for u≥2, by taking its derivative. Thus ψ(x)≤1.1056x for x≥2^27. For 1200≤x≤2^27 the finite Eratosthenes and prime-power rows in psi11.py, before any analytic estimate is applied, certify ψ(x)≤1.001x+114≤1.1056x. For the 1199 integers below 1200 logfive11.py checks ln(lcm(1,…,x)) directly. Taking integer parts supplies all real x. One can omit all these finite sieves for the alternate inequality ψ(x)≤1.1056x+2200.

Using ψ(x)≤1.1056x in the two integral rows replaces (t,A) by (625/66,0). The certified (h,j) pairs are (35.8239,763.4462) and (361.2888,7640.79), respectively. The argument for P and j/h above now gives the displayed result. The lower-prefactor corollary follows since (21.19−21.1488)262144>8192.
