# Moderate-height constants and the classical Collatz payoff

The three-moment theorem for profile $(12,13,25)$ gives the following additional bounds. For $H=\max(|u|,|v|)\ge1$,
\[
|w+u\ln2+v\ln3|>2^{-18300}H^{-4.05448}.
\]
For every positive integer $m$, and every integer $k$, one has
\[
|k\ln2-m\ln3|\ge\ln(4/3)m^{-4.05493},\qquad
|m\ln3-k|\ge(\ln3-1)m^{-4.05523}.
\]
Equality holds only at $m=1$ with $k=2,1$, respectively. The all-period classical cycle consequence is $\mathrm{Span}>1.435$ for every nontrivial primitive positive integer cycle, with arbitrary gcd. The sharper checked value is 1.43536. The last theorem uses the banked rank-return theorems and their certified CF and descent ranges.

## Prime costs at finite indices

Set $N=25n$, and $r(N)=\ln(\operatorname{lcm}(1,\ldots,26n+3)/\Phi_n)$. The prime deletion theorem supplies a set of contributing primes $p>7$, $p^2>3N+10$, $25/26<N/p<800$, for which
\[
g(y)=\{12y/25-1/2\}+2\{13y/25\}-\{y\}<0.
\]
Discard factors of the ten exceptional integers $24n+2j+1$, $0\le j\le2$, and $26n+j$, $0\le j\le6$. Each is at most $2N$. Their total lost logarithmic weight is at most $10\ln(2N)$. On every interval with the three floors fixed, $g(y)$ has slope $13/25$. The complete list of open subintervals $(l,h)$ satisfying the strict test is therefore found by listing floor jumps and intersecting each gap with the interval to the left of its zero. Endpoints may safely be discarded.

For each mesh block $u\le N\le v$, choose all primes
\[
\max(7,\lfloor\sqrt{3v+10}\rfloor,\lfloor v/h\rfloor)<p< u/l
\]
in each retained window. Because the windows are disjoint at each $N$, their common-in-block prime sets are disjoint. Subtract the sum of their lower logarithmic masses from $\psi(\lfloor26v/25\rfloor+6)$ and charge $10\operatorname{bitlength}(2v)$ for exceptions. This upper-bounds $r(N)$ even at block endpoints. The mesh starts at 25, advances by $\max(1,\lfloor u/10^5\rfloor)$, and includes the two transition points 7,000,000 and 15,000,000. Copying the Round 12 directed prime-sum algorithm leaves all comparisons integral. In units $Q=2^{27}$ the small-prime sieve encloses log primes by a 8192-entry mantissa table from 18 downward atanh terms, with total truncation and arithmetic loss less than two units. For $s\le1/8192$ the linear correction for the mantissa uses $s-s^2/2\le \ln(1+s)\le s$. Partial sums fit a signed 64-bit integer through $2^{29}$, and all scaled mesh products fit 128 bits. The binary64 square root is integer-corrected on both sides.

The analytic envelopes use Broadbent et al., arXiv:2002.11068v2, Cor. 2.1 (p.4), $\theta(x)\le(1+1.93378\cdot10^{-8})x$ for $x\ge0$, and Table 8 (p.26), relative $\psi$ errors $4.26760\cdot10^{-5},3.50306\cdot10^{-6},2.87549\cdot10^{-7}$ from $e^{20},e^{25},e^{30}$ respectively. Rosser–Schoenfeld, Thm. 13 (3.36), p.71, gives $\psi(x)-\theta(x)<1.42620\sqrt x$ for $x>0$. Cor. 15.1 (A.30), p.25, gives $|\psi(x)-x|\le .94\sqrt x+1.93378\cdot10^{-8}x$ for $11<x\le10^{19}$ by taking $b=\ln x$. For larger $x$, take $b=19\ln10$ there: the printed estimate uses the maximum of the relative square-root and $1.93378\cdot10^{-8}$ bounds. In particular $\theta(x)\ge (1-2\cdot10^{-8})x-2.37\sqrt x$ for $x\ge11$.

For $N\ge2^{39}$ take all the same gaps through 800. The prime interval endpoints exceed $\sqrt{3N+10}$ and 7. Put $d=2\cdot10^{-8}$. Per unit $N$ a retained gap contributes at least
\[
1/l-1/h-d(1/l+1/h)-2.37/\sqrt{Nl}-4/N.
\]
This follows by bounding the lost integer endpoints inwards by one unit then applying the preceding $\theta$ envelopes. For $X=26N/25+6$, the lcm contribution is at most $(1+d)X/N+1.427\sqrt X/N$. All error terms in these estimates decrease with $N$; in the tail charge $10\operatorname{bitlength}(2N_0)/N_0$ for $10\ln(2N)/N$, since $\ln(2N)/N$ decreases and $N_0=2^{39}$. Exact fraction summation proves $r(N)/N<.98074338$ in the tail. The full finite mesh, joined to this tail, gives the linear bounds in the table.

| Slope $s$ | Intercept $B$ in $r(N)\le sN+B$ | Bit loss $K$ | Exponent $\mu$ (upwards) |
|---:|---:|---:|---:|
| .99000 | 221 | 1969 | 4.08649016 |
| .98600 | 278 | 2381 | 4.07244336 |
| .98300 | 415 | 3377 | 4.06195907 |
| .98200 | 666 | 5207 | 4.05847393 |
| .98150 | 908 | 6971 | 4.05673316 |
| .98130 | 1138 | 8647 | 4.05603719 |
| .98112 | 1345 | 10156 | 4.05541097 |
| .98095 | 1781 | 13334 | 4.05481969 |
| .98085 | 2462 | 18299 | 4.05447195 |

For every $N\ge7{,}000{,}000$ the zero-intercept slope .98105961 works; from $15{,}000{,}000$ use .98097513. The all-index cost $C$ for the normalized moment rows satisfies $\ln C\le\ln70+.36N\ln2+r(N)$. Write $c=.36\ln2+s$, $E=2.683974-c$ and $F=4.663161+c$. The logarithmic exponents in the three-moment contour verifier imply $|I_{ji}|<2^{14}\exp(-2.683974N)$ and $|A_j|<2^{24}\exp(4.663161N)$. Choose the smallest multiple of 25 with $EN\ge\ln H+B+\ln70+18\ln2$. The rank-three lemma, the factor $8H$ and integral separation give $|w+u\ln2+v\ln3|>(2C|A_j|)^{-1}$ for one row. Substituting $N<(\ln H+B+\ln70+18\ln2)/E+25$ proves the table with $\mu=F/E$ and bit loss
\[
K=\left\lceil25+[B+\ln70+F(25+(B+\ln70+18\ln2)/E)]/\ln2\right\rceil
\]
or its verified rational upper rounding (using $\ln70<7\ln2$).

## The joins and the cycle consequence

Round 12's directed CF bridge gives the initial denominator range $2\le m\le2^J$ the stronger bound $(1/2)m^{-5/2}$ for $\ln3$, $J=2^{24}$, and $(\ln2/2)m^{-5/2}$ for the homogeneous ratio, $J=2^{25}$. Both prefactors exceed the respective $m=1$ value. In the tail $m\ge2^J$, the selected $N$ is at least 7,000,000 or 15,000,000, respectively, as tested by $J\ln2>7{,}000{,}000E$ or $15{,}000{,}000E$. Substituting the corresponding zero-intercept slope, absorbing $K/J$ in the exponent and, for $H\le2m$, also $\lceil\mu\rceil/J$, gives upwards rounded exponents 4.05522154 and 4.05491755. For ratio $k/m$ outside $[1,2]$ direct subtraction gives $|k\ln2-m\ln3|\ge m\ln(4/3)$. This completes the optimal-coefficient assertions.

For the large-period cycle bound it follows that $X<m^{5.05493}$ at $m\ge2^{2^{25}}$, since the banked height bound has $X<4m/(3|\Lambda|)$ under the stated candidate span. Run the Round 12 three-time Gibbs/partial-peeling slab with this $P=5.05493$ and $\beta=.43536$. The verifier substitutes $\beta,P$ into all 12 endpoint inequalities. The minimum spare is 5,993 bits in slab 10; the buffered $\beta=.435$ has 104,291 spare bits. The affine slab inequalities extend across each interval as in Round 12. For smaller $m$, re-use the banked minimum sieve below $2^{14}$. For $2^{14}\le m<2^{20}$, $k=\lceil m\log_2 3\rceil$ is the only possible slope numerator by the height bound; among the coprime rows 558 survive the minimum test. Coprimality here is the consequence of the banked Order Theorem for candidate width $<3$. For each remaining row test the distinct-factor entropy inequality at $\beta=.44$. In the sole row where it does not suffice, form the exact backward clock-cell endpoints for $0\le t\le\ell$, with eligible ranks $0\le i<\lfloor.44m\rfloor+1$. An individual cell contains strictly more ranks than its $2^{\#\mathrm{eligible}}$ compatible histories. This contradicts the same distinct-factor bound. For the remaining CF bands through $\log_2m=2^{25}$, the saved rational height witnesses are unchanged; only the width-dependent 1-factor inequalities are re-evaluated. The checks certify width 1.44 in all these finite bands. No assertion about a new cycle of either sign is used.

The verifier transcripts are generated by height_mesh.py (C++17 compiler), finite_height.py, small_width.py and tail_costs.py. The files short-band-data.txt and long-band-data.txt contain the banked CF height data. The three-moment proof and interval verifier supply the integral constants, prime-discard criterion, and finite-index nonvanishing. The Rank Returns results and Round 12 CF bridge supply the cycle inequalities and the initial denominator range.
