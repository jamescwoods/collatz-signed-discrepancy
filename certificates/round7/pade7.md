# An independent explicit bound for the homogeneous two-logarithm form

**Scope.** For all integers M<K<2M, |K ln 2−M ln 3|>2^(−129) M^(−23/2). This is an independent derivation, using Rosser–Schoenfeld's published bound for the Chebyshev function. It is a separate observation from the main all-period proof using Rhin.

Let Λ be the form in the statement, v=K−M, u=2M−K. Then u,v>0, u+v=M, and Λ=v ln(4/3)−u ln(3/2). By unique factorization Λ≠0. Put d=1 if Λ>0 and d=0 otherwise. Let n be the least positive odd integer with 17^n≥6M; thus n<log_17(6M)+2. Put L=lcm(1,…,10n+1), and define

    P=(x−2)^(6n+d) (x−3)^(7n) (x−4)^(4n) = sum c_i x^i.
    Q=L c_(7n).

For a,b consecutive members of 2,3,4 the integral I_(a,b)=L ∫_a^b P(x) x^(−7n−1) dx is Q log(b/a)+J_(a,b), with J integer. In fact integrating each power of x gives denominators dividing L since 1≤|i−7n|≤10n+1. For i<7n the denominators from endpoints are cleared by c_i: P(3x) has all coefficients divisible by 3^(7n), while P(4x) has all coefficients divisible by 2^(14n+d), so 3^(7n−i)|c_i and 4^(7n−i)|c_i. These account for every endpoint denominator. Every coefficient c_i is nonzero with sign (−1)^(17n+d−i), by elementary symmetric expansion. This makes the sign of Q equal to (−1)^d, hence QΛ<0.

The two integrals have opposite signs, strictly negative and strictly positive in that order; only the factor (x−3)^(7n) changes sign in (2,4). Therefore

    0< v I_(3,4)−u I_(2,3) = QΛ + v J_(3,4)−u J_(2,3),

and the last integer vJ_(3,4)−uJ_(2,3) is at least one. This supplies nonvanishing without any irrationality estimate.

Rosser–Schoenfeld (1962), Theorem 12, gives ψ(h)<1.03883h throughout h>0. The identity log lcm(1,…,h)=ψ(h) and 1.03883<log(17/6) give L<(17/6)^(10n+1). The companion checker certifies the logarithmic comparison via a positive rational partial sum. To bound both integral errors put B(x)=|x−2|^6 |x−3|^7 |x−4|^4/x^7. The verifier proves by directed integer arithmetic

    (17/6)^10 max_(2≤x≤4) B(x) < 1/17.

Indeed it takes the product of the factorwise maxima on each [j/10000,(j+1)/10000], for 20000≤j<40000, including the maximum endpoint bound at the cusp 3. Since (x−2)^d/x≤1 in this range and each integration interval has length one, both |I|<3/17^n. Thus |Q| |Λ|>1−3M/17^n≥1/2.

To bound Q use the absolute-coefficient evaluation at x=−2. The compressed coefficient is at most |P(−2)|/2^(7n), giving

    |Q| < 12 [(17/6)^10 ·4^6 ·5^7 ·6^4 / 2^7]^n < 12 ·2^(47n).

Finally the integer inequalities 2^94<17^23 and 6^23<2^60 imply

    2|Q|<24·2^94 (6M)^(47/log_2(17)) < 2^129 M^(23/2).

This proves the claim. For positive classical rational rows of span≤2 in the candidate slope strip it gives X < 2^130 M^(25/2). Its constant and threshold are numerical; no appeal to an unspecified asymptotic logarithmic-form estimate enters.

**Prior-art scope.** This is a simplified variant of the simultaneous integral technique on [2,3] and [3,4] described in Q. Wu & L. Wang and earlier referenced authors. No claim of priority. The base prime-number estimate is [Rosser–Schoenfeld, 1962, Theorem 12](https://doi.org/10.1215/ijm/1255631807). Its original statement is inequality (3.35). The logarithmic-form verification file is pade7.py.

## Optional larger-height improvement with numerical onset

For M≥2^131072 the same proof gives |Λ|>2^(−124) M^(−10), or X<2^125 M^11 on the specified positive strip. Set n to the least positive odd integer with 25^n≥6M. The verifier checks 25^25000<6·2^131072, so x=10n+1≥250000. Rosser–Schoenfeld (1962), Theorem 13 (3.36), give ψ(x)−θ(x)<1.42620 sqrt(x) for all x>0. Broadbent, Kadiri, Lumley, Ng and Wilk, *Mathematics of Computation* (2021), Corollary 2.1, give θ(x)≤(1+1.93378·10^(−8))x for all x≥0. Thus for x≥250000,

    ψ(x)/x ≤ 1+1.93378·10^(−8)+1.42620/500 < log(2727/1000).

Write c=2727/1000. The same 20,000 rational subintervals prove c^10 max B(x)<1/25. The coefficient test is c^10 ·4^6 ·5^7 ·6^4/2^7<25^10. Thus |I|<3/25^n, |Q|<12·25^(10n); the existing sign proof gives 2|Q||Λ|≥1. Since n<log_25(6M)+2 and 24·6^10·25^20<2^124, this proves the claim. [Original Broadbent et al., Corollary 2.1](https://doi.org/10.1090/mcom/3643).
