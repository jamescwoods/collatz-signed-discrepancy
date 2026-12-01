# Symmetric integral: exact prime-power deletion and effective log-form refinement

The integral and its analytic majorants are those of Round 9. Write F=(x−28)(x−42)(x−30)(x−40)(x−35)^2, R=F^n/[x(70−x)]^(2n+1), L=lcm(1,...,2n), C=70·2^n L, with odd positive n. Let (Q,J1,J2) be the integer triple of the common log coefficient and the two rational parts for intervals [35,40] and [40,42] after multiplication by C. The following test covers each prime p>7 and each available power p^t of L. The endpoint primes 2,3,5,7 have separate contents in the Round 9 normalization; in particular the classification for a factor of 2 is in round9/lucas9.md.

## Exact residue criterion

Write u=x−35. Let B_i=[u^i]B(u), where B(u) is the polynomial part of R in this coordinate. Write a_i for the pole coefficients as in round9/aux9.md, so
R=B(u)+Σ_i a_i[(35+u)^(-i)+(35−u)^(-i)]. For i<0 or i>2n−2 set B_i=0. For p>7 all these coefficients are p-integral. Let a=v_p(L)≥1, 1≤t≤a, and evaluate at U=5,7. The normalized rational primitive modulo p^t is

$$
S_t(U)=70\,2^n
\sum_{\substack{1\le h\le 2n\\v_p(h)>a-t}}\frac{L}{h}
\left[B_{h-1} U^h+a_{h+1}\big((35-U)^{-h}-(35+U)^{-h}\big)\right]\pmod{p^t}.
$$

Then **p^t divides the full triple if and only if both S_t(5) and S_t(7) vanish**. Indeed the displayed formula integrates all the terms except the simple poles from 0 to U. The rational parts of these two cumulative primitives are J1 and J1+J2; Q is already divisible by p^a. Every omitted summand contains p^t in L/h and every endpoint is a p-unit. Thus the test includes cancellation between terms and works without lifting individual denominators independently. It is finite modular arithmetic at fixed n,p,t.

If n<P=p^a≤2n then, for t=1, only h=P can contribute. Fermat gives U^P=U and (35±U)^(-P)=(35±U)^(-1) modulo p. Dividing out the p-unit 70·2^n(L/P) leaves

$$
U\left[B_{P-1}+\frac{2a_{P+1}}{1225-U^2}\right].
$$

The values of 1225−U² are 1200 and 1176. Their difference is 24 and all factors are p-units. Hence p divides the triple exactly when p divides both B_(P−1) and a_(P+1).

**An interval test that fails.** For the coefficient a_(h+1)=[x^(2n−h)] F(x)^n/(70−x)^(2n+1), the degree-only sufficient Frobenius test from Round 9 removes every p-th power. Put r=n mod p, s=2r mod p. After removal, the four simple zeros contribute total degree 4r, the double zero contributes s, and the pole at 70 contributes a residual polynomial exponent p−1−s. The denominator left in the series is a p-th power of a unit at zero. The residual polynomial has degree 4r+p−1≥s on every floor cell. The test requiring degree strictly below the target s therefore gives **no safe prime interval** for this coefficient. This says nothing about additional internal coefficient identities or the joint endpoint gcd. For example, (n,p)=(21,23) and (77,103) really do permit division.

**An actual anti-deletion corridor.** If n<P=p^a<2n, d=2n−P, and p>max(7,200^d), then p cannot be deleted, even once. To see this, set j=(d−1)/2 and expand R at infinity in the coordinate u. The relevant polynomial coefficient is the negative of the z^j coefficient of

$$
(1-25z)^n(1-49z)^n(1-1225z)^{-2n-1}.
$$

Since j<p, reducing the generalized binomial coefficients gives B_(P−1) = −[z^j]G_d(z) modulo p, where

$$
G_d(z)=(1-25z)^{d/2}(1-49z)^{d/2}(1-1225z)^{-d-1}.
$$

The coefficients of log G_d in positive degree i are ((d+1)1225^i−d(25^i+49^i)/2)/i>0. Consequently all coefficients of G_d are positive. The coefficients of G_d(4z) are integers since sqrt(1−4z)=1−2Σ_{i≥1}Cat_(i−1) z^i, obtained from the quadratic Catalan recurrence. At z=1/9800 each numerator factor in G_d(4z) is at most 1 and the denominator is 2^(−d−1). Therefore

$$
0<[z^j]G_d(4z)\le 9800^j\,2^{d+1}<200^d<p.
$$

The first of the two required residues cannot vanish. At d=1 it is simply −1, so no p>7 is deleted regardless of size. This logarithmic-width edge does not disprove exponential savings contributed by the rest of L.

## All-period improvement without assuming a prime deletion

For every integer k and positive integer m the three-factor integral gives BOTH

$$
|k\ln 2-m\ln 3|>2^{-252000}m^{-33/8},\qquad
|k\ln 2-m\ln 3|>2^{-770000}m^{-25781/6250}.
$$

Here 33/8=4.125 and 25781/6250=4.12496. These statements trade prefactor for asymptotic exponent; the Round 9 prefactor 2^−73 is better on moderate scales. The previous 2018 BLS paper attributes the corresponding historical 5.125 irrationality-measure bound for log 3 to Salikhov; no priority claim for the symmetric factors or the rounded limiting exponent is intended.

Let ψ and θ_P denote the Chebyshev functions. Broadbent, Kadiri, Lumley, Ng and Wilk, Cor. 2.1, assert θ_P(x)≤(1+1.93378·10^−8)x for every x≥0. Rosser–Schoenfeld, Thm. 13 (3.36), give ψ(x)−θ_P(x)<1.42620 sqrt(x) for x>0. For any epsilon>0, apply A sqrt(n)≤epsilon n+A²/(4epsilon) with x=2n:

$$
\ln L < \left(2+2(1.93378\cdot 10^{-8})+\epsilon\right)n
+\frac{1.42620^2}{2\epsilon}.
$$

This gives L<2^K lambda^n at EVERY n for the two rows (epsilon,lambda,K)=(0.00002995,7.38928,49100) and (0.0000098,7.38913,150000). The coefficients and arguments are explicit; the Chebyshev error is paid as a finite constant instead of increasing the logarithmic slope throughout the proof.

Use the banked archimedean majorants u_*=.00397448, d_*=.00397447, B=8102 and obtain strict directed rational bounds h≤−log₂(2 lambda u_*), j≥log₂(2 lambda B), s≥log₂(B/d_*). The values below use rational floors/ceilings at 10^-7. For m≥1 choose n least odd with 2^(hn)≥2^(K+1)m. The signed difference of the two integrals has 0<E<1/2, exactly because (70·5/1176)2^K m(2 lambda u_*)^n<1/2. Outside 25/16≤k/m≤2 the Round 9 elementary |Λ|>m/128 suffices; inside, its positive coefficient of the first integral is at least m/8. If E differs from C a_1 Λ by a nonzero integer, |C a_1 Λ|>1/2 and C|a_1|<2^(K+1+jn). In the zero-integer case the normalizer cancels, giving |Λ|>2^(-25)m·2^(-sn). Since n<(log₂(m)+K+1)/h+2, the common exponent is max(j/h,s/h−1) and a valid prefactor loss in bits is the ceiling of

$$
\max\left\{2+K+2j+(K+1)j/h,\quad 25+2s+(K+1)s/h\right\}.
$$

The verified losses are 251710 and 768816, rounded outward above. The certificate uses directed logarithms for these comparisons and the elementary square bound, independent of numerical prime statistics. Every degree and extremum in the integral is unchanged from Round 9. The proof of the exponent change uses the full L; no lower bound exponential in n for the symmetric triple's gcd is asserted. Even replacing L^(1/n) by its ideal limiting value exp(2) in the specific Round 9 upper majorants leaves their exponent larger than 4.1249. Reaching 4.116201 by that calculation requires an additional improvement.

**Audit.** prime10.py computes coefficients from independent expansions at 0 and infinity, compares the modular criterion to the exact integral primitive at all odd n≤81 for p>7, and verifies the positive-coefficient corridor and both all-period inequalities. The 722 modular tests include 11 above the first p-adic digit. Both possible powers in the text are exponents of unnormalized homogeneous forms, with k unrestricted.

**Primary sources.** [Broadbent et al., Corollary 2.1](https://arxiv.org/pdf/2002.11068); [Rosser–Schoenfeld, Theorem 13, (3.36)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf); [Bondareva–Luchin–Salikhov, historical statement p. 18, and Theorem 1](https://www.mathnet.ru/eng/cheb619).
