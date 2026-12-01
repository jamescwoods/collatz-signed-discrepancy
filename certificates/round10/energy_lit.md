# Fixed-denominator exponential energy

Let f_i=2^(-i/m) for 0<=i<m and let E(delta) count ordered quadruples with |f_i+f_j-f_k-f_l|<=delta. Index sets may be restricted, since dropping restrictions only increases the count. All exponents here refer to the full m, and constants are uniform in m unless qualified.

## Two unconditional bounds

1. For every m and delta>=0, E(delta) is O(m^(5/2)+delta m^4).
2. At delta<=C/m^2 for fixed C, E(delta) is O_(C,epsilon)(m^(123/50+epsilon)) for every epsilon>0. This uses Bloom, Theorem 2. Its c=23/50+epsilon is too large for either proposed high-slab gain. Statement 2 alone supplies no uniform m^(2.46+epsilon)+delta m^4 bound. Neither exponent is claimed optimal for this specific exponential.

**Proof of 1.** Order each pair of indices internally and set d equal to their difference, writing the smaller index i. Its pair sum P is f_i(1+f_d), with 1<=P<=2. The derivative of log_2 on this interval is less than 2. Put G(x)=log_2(1+2^(-x)). A counted quadruple implies
[
 |(i-i')-m(G(d/m)-G(d'/m))|le 2m\delta .
]
For delta>=1/(8m) this allows at most 1+4m delta possible differences and at most m choices of i for each, giving O(delta m^4) after allowing all d,d' and pair orders. Otherwise the integer difference is unique, if it exists, so it suffices to bound the number of d,d' for which the expression m(G(d/m)-G(d'/m)) is within 2m delta of an integer.

For 1<=h<=sqrt(m), put g(t)=hmG(t/m). Its second derivative lies between h/(8m) and h/(4m), since G''(x)=(ln 2)u/(1+u)^2, u=2^(-x) in [1/2,1]. Write e(t)=exp(2 pi i t). Then |S_h|=|sum_(0<=d<m) e(g(d))|=O(sqrt(hm)). Here is a proof with absolute constants. Choose eta=(1/8)sqrt(h/m). The monotone derivative g' crosses O(h+1) unit intervals. Delete the index intervals where g' is within eta of an integer, and the unit intervals meeting their ends. Their total cost is O((h+1)(1+eta m/h)), by the lower bound for g''. On each remaining interval, consecutive phase increments are monotone and lie in [j+eta,j+1-eta] for some integer j. Summation by parts using e(g(d))=(e(g(d+1))-e(g(d)))/(e(g(d+1)-g(d))-1) bounds the interval sum by O(1/eta): the real part of 1/(e(t)-1) is constant and its imaginary part is monotone of size O(1/eta) there. Adding the costs proves the estimate.

Let H=max(1,floor(sqrt(m))). The Fejer polynomial H^(-1)|sum_(0<=j<H)e(jx)|^2 is at least 4H/pi^2 for ||x||<=1/(2H), by the finite geometric series and the elementary sine bounds. For any center a modulo one the number of pairs in the arc ||mG(d/m)-mG(d'/m)-a||<=1/(2H) is therefore O((m^2+sum_(1<=h<H)|S_h|^2)/H)=O(m^(3/2)). Indeed, the Fourier coefficients of the Fejer polynomial are 1-|h|/H for |h|<H and translation multiplies them by phases of modulus one. Cover the desired arc by O(1+m delta H) such arcs. Multiplying by the m choices of i and the four possible orderings proves 1. The argument includes delta=0.

**Proof of 2.** Put A_i=floor(16m^2 f_i). For each interior triple, the second difference before rounding is at least 8(ln 2)^2>2 by integrating the second derivative twice over unit intervals. Rounding decreases it by less than 2. The numbers are strictly decreasing (consecutive unrounded gaps exceed 1) and, read in reverse, give a convex set of m integers. Any near equality has rounded difference A_i+A_j-A_k-A_l of absolute value <=16C+2. For each integer offset s the number of representations is bounded by the unshifted additive energy by Cauchy-Schwarz on the pair-sum counting function. Bloom's theorem applies to this convex set and proves 2. At zero tolerance alone the answer is exactly 2m^2-m: multiply the relation by 2^((m-1)/m) and use the independence of 1,t,...,t^(m-1) for t=2^(1/m), by Eisenstein's criterion. This equality says nothing about a polynomially small tolerance.

## The conditional block calculation

Fix all stencils and a trimmed cell with n available ranks; assume p>=5, X>=m^p, y_i=X f_i+O(m), and each fixed shift difference is bounded in size by a constant D and is nonzero. The length of a second paired difference of y_i is O_D(X/m^2+m)=O_D(X/m^2). Its exponential part equals X f_i times the product of two factors (2^(-u/m)-2^(-v/m)); for distinct fixed bounded integers u,v the absolute value of each factor is between c_D/m and C_D/m. Consequently approximate equalities in one second-difference list, at zero tolerance on its perturbed y-values, give energy bounded by E(O_D(m^3/X)).

For the ten-term expression, write the sum as a head of two y-values and a tail of two second differences. Equality of two outputs forces their heads to be within O_D(X/m^2); at most E(O_D(1/m^2)) head quadruples qualify (the O(m) head perturbations are absorbed). For *each* head quadruple, the required offset s of the tail is fixed. If r(t) counts tail representations, sum_t r(t)r(t-s)<=sum_t r(t)^2. If the two second-difference lists A,B, including multiplicity, use different stencils, their joint additive energy is sum_d r_(A-A)(d) r_(B-B)(-d), at most sqrt(E(A) E(B)) by another Cauchy-Schwarz inequality. Thus the collision probability is at most

    E(O_D(m^-2)) E(O_D(m^3/X)) / n^8.

Distinct-shift products prevent a zero main term, including when some subset sums in the expanded differences coincide. If n=m^(1-o(1)) and E(C/m^2)<=m^(2+c+o(1)) for each fixed C, the rank entropy gain at p>=5 is at least (4-2c-o(1)) log_2 m. Entropy here is conditional on choices of cells and shifts and is bounded below by minus the logarithm of the collision probability. The energy statement alone gives no per-cell conclusion when n is small.

For the eleven-term version the head is y_i plus a first difference centred at j. Its tail has size O_D(X/m^2). Given a reference head (i',j') and the head closeness requirement, there are O_D(1) choices for i, since the first differences have size O_D(X/m) and the unperturbed y_i values have spacing at least cX/m. Given i, there are O_D(1) choices for j since the main exponential of a fixed nonzero first difference has spacing at least c_D X/m^2 and the perturbation is O(m). Thus there are O_D(n^2) possible head quadruples and the entropy gain improves to (4-c-o(1)) log_2 m, at the price of an additional bit-mark term. If 4<=p<5 the tail tolerance is m^(3-p); a bound covering only the critical width cannot automatically be used there. Under the stronger all-delta hypothesis E(delta)<=m^o(1)(m^(2+c)+delta m^4), the tail loss c is replaced by max(c,5-p), with the head calculation unchanged. The deterministic head proof uses two distinct nonzero shifts for the first difference, as in the proposed stencils.

## Which published theorems apply

* Robert and Sargos, *Three-dimensional exponential sums with monomials*, J. Reine Angew. Math. 591 (2006), Theorem 2 and (1.4)-(1.5). The input is four values n^a on a dyadic interval for fixed a distinct from 0 and 1. The parameter in the exponent of the geometric progression in this problem is divided by m. It is not an instance of their theorem. Their dual transformation replaces a by a/(a-1). https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf
* Huang, *The density of rational points near hypersurfaces*, Theorem 1 and equations (1.11) and (1.16). On a compact sufficiently smooth hypersurface in R^3 with Gaussian curvature bounded away from zero its error term is Q^2 exp(c sqrt(log Q)), for a count summed over q<=Q. Factoring out one exponential reduces the four-term inequality to an error O(delta) in c/m near Phi(u,v)=-log_2(1+2^-u-2^-v). For S=1+2^-u-2^-v bounded away from zero, direct differentiation gives det(Hess Phi)=-(ln 2)^2 2^(-u-v)/S^3. This checks curvature. The mesh in the reduced problem has the *fixed* denominator m and each triple can have up to m translates. Applying the cumulative theorem with Q=m does not permit dividing the answer by m to control that individual mesh. The same denominator issue affects Huang's 2015 work on planar curves; it also concerns a different dimension. https://arxiv.org/pdf/1711.01390 and https://arxiv.org/pdf/1403.7388
* Robert and Sargos' 2003 Acta Arithmetica paper, Theorem 1, is a third-derivative estimate for a mean of absolute exponential sums. It is not a four-variable spacing estimate for the given function. The reference “Sargos (2003)” alone does not uniquely specify a theorem. Huxley's 1996 book, in particular Chapters 3–4, concerns estimates for points near curves, among other topics. I did not identify a fixed-dilation surface theorem there that supplies the required exponent. No numerical bound is attributed to either source here. https://perso.univ-st-etienne.fr/rool6510/robert-2003-acta.pdf and https://academic.oup.com/book/54031/chapter-abstract/422207792
* Bloom, *Control and its applications in additive combinatorics*, Theorem 2, p. 3: a convex finite set A in R has additive energy O_epsilon(|A|^(123/50+epsilon)) for every epsilon>0. This is the only external quantitative estimate used above. https://arxiv.org/pdf/2501.09470

The gap is specific: a fixed-m bound for near equality on the full exponential list at width C/m^2 with c below the stated hybrid thresholds. The upper estimates here do not rule out c=0.

## A quantitative exceptional-period theorem

There is a stronger unconditional conclusion if an exceptional set of reduced periods is retained. Fix 0<eta<1. For Q sufficiently large, outside at most
[
 O_\eta\left(Q^{1-\eta} (1+\log Q)\exp(C\sqrt{\log Q})\right)
]
integers m in (Q/2,Q], the inequalities
[
 E_m(\delta)\ll m^\eta(m^2+\delta m^4)
]
hold simultaneously for every delta>=0. The constant C comes from Huang's fixed surface, with no explicit numerical value invoked. This concerns denominators m and counts no Collatz orbits.

**Proof.** Write the indices as i,i+a,i+b,i+c. Dividing the spacing condition by f_i>=1/2 gives |2^(-c/m)-S|<=2 delta for S=1+2^(-a/m)-2^(-b/m). For delta<=1/16 the contributing S lie in [3/8,17/8], since c/m lies in [-1,1]. The mean value theorem for -log_2 on this compact interval yields |c/m-Phi(a/m,b/m)|<=10 delta, uniformly. The parameters (a/m,b/m) lie in a fixed compact square and the contributing part lies in the open regular chart S>1/4. Cover it by a finite family of smooth nonnegative weights dominating 1 with compact supports in this regular chart on which the Hessian is nondegenerate. Compact subcharts can also be chosen so the gradient map is a diffeomorphism onto its image. Each triple of differences has at most m choices for i.

When delta<1/(40Q), at most one c occurs for given m,a,b, and each triple contributes to Huang's count with ||m Phi(a/m,b/m)||<=10Q delta. Use 11Q delta as the strict threshold, which is less than 1/2; delta=0 follows from the positive-tolerance bound or its direct count above. Summing his weighted estimate (Theorem 2, (1.11) and (1.16) for n=3) over the patches and multiplying by Q gives
[
 \sum_{Q/2<m\le Q} E_m(\delta)
 \ll \delta Q^5+Q^3\exp(C\sqrt{\log Q}).
]
For delta>=1/(40Q), a direct bound E_m(delta)=O(m^3(1+m delta))=O(delta m^4) holds in this dyadic block, since for fixed i,j,k consecutive candidate f_l are separated by at least (ln 2)/(2m). This proves the same aggregate bound there as well.

Apply the counting form of Markov's inequality at delta=Q^-2 and at its dyadic multiples up to 1/(40Q). Each exceptional set for threshold Q^eta(Q^2+delta Q^4) has the asserted size without the logarithm. There are O(1+log Q) thresholds. Monotonicity of E covers the intervening tolerances, including everything below Q^-2; larger tolerances were covered directly. Replacing Q by m in the inequality costs only an absolute factor. This establishes the claimed exceptional-period count. In particular one may take eta smaller than either proposed break-even energy-loss constant, with a power-saving exceptional set for that choice of eta. It remains possible that periods of putative high cycles cluster in that exceptional set.

**Which periods matter.** The standard least-denominator argument is particularly important here. For observed height X>=m^(2+epsilon) on a bounded-span positive integer cycle, the height inequality X<=C m/(k ln2-m ln3) gives |k/m-log_2 3|<1/(2m^2) for all sufficiently large m. Since (k,m)=1, Legendre's convergent criterion puts m in the convergent-denominator sequence of log_2 3. This contains O(log Q) terms up to Q and O(1) in a dyadic interval (two successive denominator recurrences more than double a denominator). The exceptional-period theorem cannot guarantee good energy at even one of these high-height candidates. Its new content concerns the exponential energy; comparisons of generic period counts alone overstate its implications for cycles.

The constants in the dyadic Markov calculation can be chosen independently of 0<eta<1. Taking eta=(log Q)^(-1/3) therefore gives a single set of periods off which E_m(delta)<=m^o(1)(m^2+delta m^4) uniformly in delta, with at most O(Q exp(-0.5(log Q)^(2/3))) exceptional m in (Q/2,Q] for all sufficiently large Q. Equivalently, one may keep a fixed eta and subtract at most 2 eta from a four-center rank dimension in calculations mixing two near-energy bounds. At tolerances above m^-2 each occurrence loses eta in addition to any loss from the volume term.

Computational checks are in energy_aux10.py. They include 24,840 actual or outward-rounded near quadruples in the small-tolerance surface reduction, upper and lower edges of the regular patch, uniqueness of the third difference, the Q-to-one lifting bound, and the exact normalized Hessian determinant on 141 rational grid points.
