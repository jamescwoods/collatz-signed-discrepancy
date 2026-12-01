# An explicitly effective homogeneous two-logarithm estimate

**Proposition.** For integers m<k<2m and m≥2^262144, put Λ=k ln 2−m ln 3. Then
$$
|\Lambda|>2^{-11259}m^{-1123/145}.
$$
Consequently, a positive row with width at most 2 and height bound X≤4m/(3Λ) satisfies X<m^8.79 when Λ>0. All powers of m here refer to the reduced odd period in the application.

**Prior art.** The six polynomials below are Rhin’s auxiliary factors, displayed by W. Zudilin in §3.4 of [*An essay on irrationality measures of logarithms*](https://www.math.ru.nl/~zudilin/PS/pi.pdf), after the change of variable z=x/3. The numerical powers, choice of signs and effective constants below are verified directly. No asymptotic irrationality-exponent threshold is used.

**Proof.** Put
$$
(f_i)=(x-2,x-3,x-4,5x-12,17x^2-102x+144,19x^2-108x+144),
\quad(a_i)=(553,705,448,108,38,56).
$$
Choose the least positive odd n such that 2^(725n)≥6m. Then n<log₂(6m)/725+2. Since 2^k and 3^m differ, Λ≠0. Let d=1 for Λ>0 and d=0 otherwise. Define
$$
P(x)=(x-2)^d\prod_i f_i(x)^{a_i n}=\sum_i p_i x^i,\quad
L=\operatorname{lcm}(1,\ldots,1002n+1),\quad Q=Lp_{1000n}.
$$
The degree is 2002n+d. Every factor has positive leading coefficient and only positive real roots (for the quadratics use the discriminant and the sum and product of roots). Thus every p_i is nonzero of sign (−1)^(2002n+d−i), and QΛ<0.

For (A,B) equal to (2,3) or (3,4), let I(A,B)=L∫_A^B P(x)/x^(1000n+1) dx. Termwise integration gives I(A,B)=Q ln(B/A)+J(A,B) with J(A,B) integral. Indeed every nonlogarithmic term has divisor |i−1000n|≤1002n+1 dividing L. For i<1000n the powers of 2,3,4 in its endpoints also need clearing. The largest common powers of 2 in the coefficients of f_i(4x) have exponents (1,0,2,2,3,4), whose scalar product with (a_i) equals 2003. The largest common powers of 3 in the coefficients of f_i(3x) have exponents (0,1,0,1,2,2), giving 1001. Hence the coefficients of P(4x) are divisible by 4^(1000n) and those of P(3x) are divisible by 3^(1000n). This makes p_i/4^(1000n−i), p_i/2^(1000n−i), and p_i/3^(1000n−i) integral.

The integrand is negative in (2,3) and positive in (3,4), apart from finitely many zeros: the first factor is positive, the second has odd exponent, and the remaining four have even exponents. Set v=k−m, u=2m−k, so v,u>0 and v+u=m. Then Λ=v ln(4/3)−u ln(3/2). Consequently
$$
0<vI(3,4)-uI(2,3)=Q\Lambda+vJ(3,4)-uJ(2,3).
$$
As QΛ<0, the last integer vJ(3,4)−uJ(2,3) is at least 1.

Set c=2727/1000 and H=1002n+1>250000. By [Rosser–Schoenfeld, Theorem 13 (3.36)](https://doi.org/10.1215/ijm/1255631807), ψ(H)−ϑ(H)<1.42620√H. By [Broadbent et al., Corollary 2.1](https://doi.org/10.1090/mcom/3643), ϑ(H)≤(1+1.93378·10^(−8))H. Thus log(L)=ψ(H)<H log c. The numerical logarithm inequality follows by summing 15 positive terms of the series for 2 atanh((c−1)/(c+1)).

Two rational bounds suffice. Write F=∏ |f_i|^a_i and R=14/5. The included verifier certifies
$$
 c^{1002} F(x)/x^{1000}<2^{-725}\quad(2\le x\le4),\qquad
 c^{1002} F(-R)/R^{1000}<2^{5615}.
$$
The first inequality uses an adaptive cover of [2,4] by closed dyadic intervals. For each factor, exact endpoint and internal-vertex evaluation give its maximum absolute value on the interval. The denominator is bounded below at its left endpoint. Integer cross-multiplication proves each leaf inequality. The second inequality is a single cross-multiplication. Since (x−2)^d/x≤1 and the integration intervals have length one, each |I(A,B)|<3·2^(−725n). Therefore 0<vI(3,4)−uI(2,3)<3m·2^(−725n)≤1/2, giving 2|QΛ|>1.

All coefficients have alternating signs. Therefore |p_(1000n)|≤|P(−R)|/R^(1000n), which gives |Q|<c(R+2)^d·2^(5615n)<16·2^(5615n). Finally
$$
\log_2(2|Q|)<5+11230+(5615/725)\log_2(6m)
<11259+(1123/145)\log_2 m .
$$
This proves the proposition. The height claim uses 1+1123/145+11260/262144<879/100 and 4/3<2.
