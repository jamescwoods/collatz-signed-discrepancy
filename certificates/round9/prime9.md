# A genuine uniform prime deletion in the original six-factor integral

The statement here refers specifically to the integrand in the supplied Round 8 Padé appendix. Its improvement is small. The stronger effective bound in Round 9 uses the symmetric integral independently.

Write $P(x)=(x-2)^d\prod f_i(x)^{a_i n}$ for $d=0,1$, $a=(553,705,448,108,38,56)$, and the six polynomials with degrees $b=(1,1,1,1,2,2)$ given in prime9.py. Put $A=1000n$ and $L=\operatorname{lcm}(1,\ldots,1002n+1)$. The two integrals on [2,3] and [3,4] of $LP(x)x^{-A-1}$ are $Q\log(B/A')+J_{A',B}$, with $Q=L[x^A]P$ and integer $J_{A',B}$.

Put $l=50092/10^5$, $r=50098/10^5$. For odd $n\ge251$, define the squarefree product
$$
\Delta_n=\prod_{n/r<p\le n/l,\,p^2>1002n+1}p.
$$
Then $\Delta_n\mid\gcd(Q,J_{2,3},J_{3,4})$ and $\log\Delta_n> n/5000$ for every $n\ge2^{60}$. Thus the factor can be divided out simultaneously at both endpoints. This construction uses a sufficient deletion, and does not identify all common prime powers.

**Proof.** For each indicated $p>3$, Frobenius gives $P(x)=Q_p(x^p)R_p(x)$ modulo $p$, where
$$R_p=(x-2)^d\prod f_i^{(a_i n\bmod p)}.$$
All exponents congruent to $A$ modulo $p$ vanish if $d+\sum_i b_i(a_i n\bmod p)<(1000n\bmod p)$. The difference divided by $p$, before the extra $d/p$, is $S(t)=\sum b_i\{a_i t\}-\{1000t\}$ with $t=n/p$. Its slope on every floor cell is 1002. Splitting at $j/a_i,j/1000$ on $[0,1]$ gives exactly 2824 cells and $S(t)<0$ precisely for $277/553\le t<251/501$. These endpoints and the complete enumeration are verified by rational comparison in prime9.py. On $[l,r]$ the largest $S$ is $-451/25000$, so even the offset $d=1$ cannot contribute to the forbidden residue class. The given prime occurs in $L$ exactly once. In the rational primitive, if $p$ does not divide the divisor $i-A$, the scaling $L$ already supplies the prime. If $p\mid i-A\ne0$, then $p$ divides $[x^i]P$ and $p^2\nmid i-A$. The only further denominators come from endpoint powers of $2$ and $3$. Thus all nonlogarithmic terms, as well as $Q$, have $p$-adic valuation at least one. Distinct primes give the product.

For $n\ge2^{60}$ the square condition holds throughout the band and $n/r\ge e^{40}$ (use $\log 2>2/3$). Broadbent, Kadiri, Lumley, Ng and Wilk, *Sharper bounds for the Chebyshev function $\theta(x)$*, Theorem 1 (1.1)–(1.2) with $k=0$, $X_0=X_1=e^{40}$ and the entry $\epsilon(40)=1.93378\times10^{-8}$, give upper relative error $M_0=\epsilon(40)$ and lower relative error $m_0=\epsilon(40)+1.03883(e^{-20}+e^{-80/3}+e^{-32})$. Both are below $10^{-6}$; the table's $\epsilon$ concerns $\psi$, and Theorem 1 performs the conversion for $\theta$. Subtract the upper bound at $n/r$ from the lower bound at $n/l$. The coefficient $(1-10^{-6})/l-(1+10^{-6})/r$ exceeds $1/5000$ exactly. For scale, the saving in the earlier integral is only approximately 0.00029 bits per unit $n$ against a previously certified decay of 725 bits per unit.

[Published paper, Theorem 1](https://arxiv.org/pdf/2002.11068) · [DOI 10.1090/mcom/3643](https://doi.org/10.1090/mcom/3643)
