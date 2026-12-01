# A uniform effective homogeneous logarithmic form

For every positive integer $m$ and every integer $k$,
\[
 |k\ln 2-m\ln 3|>2^{-73}m^{-168746/40845}.
\]
The exponent is 4.131374709267 to the displayed precision. For a positive cycle row of span at most two the banked height bound gives $X<m^{5.132}$ when $m\ge2^{262144}$. The height application uses only positive $\Lambda$. The logarithmic-form bound holds with either sign.

**Attribution.** The three symmetric factors and intervals are Salikhov's. Bondareva–Luchin–Salikhov list them as the first three factors of (7) and credit their reference [3]. Their Lemmas 3–4 clear the same endpoint primes for their eight-factor version. We derive the effective constants for the three-factor specialization directly. [Bondareva–Luchin–Salikhov, pp. 20–23](https://www.mathnet.ru/eng/cheb619).

**Integral and clearing.** Set $t=(x-35)^2$ and $F=t(t-25)(t-49)$. Its six roots $v$, counted with multiplicities, are $28,42,30,40,35,35$. For odd $n>0$ put
\[
 R_n(x)=F(x)^n/[x(70-x)]^{2n+1},\qquad
 \omega_1=\int_{35}^{40}R_n(x)\,dx,\quad \omega_2=\int_{40}^{42}R_n(x)\,dx .
\]
Reflection in 35 gives
\[
 R_n(x)=Q(x)+\sum_{i=1}^{2n+1}a_i[x^{-i}+(70-x)^{-i}].
\]
Polynomial division by a denominator with unit leading coefficient gives $Q\in\mathbb Z[x]$ of degree $2n-2$. Write $p_l=[x^l]F(x)^n$, $d_i=2n+1-i$. Taylor expansion at zero gives
\[
 a_i=\sum_{l=0}^{d_i}p_l {2n+d_i-l\choose d_i-l}70^{-(2n+1+d_i-l)}.
\]
The contents of $F(8x),F(3x),F(5x),F(7x)$ at their respective primes have valuations $7,2,4,4$, by adding the contents of the six linear factors. For $p=5,7$ this gives $v_p(p_l)\ge4n-l$, hence $v_p(a_i)\ge i-2$. At 3 it gives $v_3(a_i)\ge2n-d_i=i-1$. At 2, $v_2(p_l)\ge7n-3l$ gives $v_2(a_i)\ge5n-1-3d_i=3i-4-n$. All other primes have nonnegative valuations. Thus $70\cdot2^n a_i$ is an integer divisible by each possible endpoint $35,40,42,30,28$ raised to the power $i-1$. Integrating each higher pole introduces only a factor $i-1\le2n$. Integrating $Q$ introduces denominators at most $2n-1$. At the simple poles the primitive is $a_1\ln(x/(70-x))$. Consequently, for $L=\mathrm{lcm}(1,\ldots,2n)$, $C=70\cdot2^n L$, both $Ca_1$ and the two numbers $C\omega_1-Ca_1\ln(4/3)$, $C\omega_2-Ca_1\ln(9/8)$ are integers.

**Analytic bounds.** For $n\ge64000$, $L<7.415^n$ by the explicit prime-function proof in psi9.md and psi9.py. That proof checks a finite interval by sieve and applies Rosser–Schoenfeld Thm. 13 (3.36) and Broadbent et al. Corollary 2.1 at their printed ranges. [Rosser–Schoenfeld](https://doi.org/10.1215/ijm/1255631807) · [Broadbent et al.](https://doi.org/10.1090/mcom/3643).

Write $f(t)=|t(t-25)(t-49)|/(1225-t)^2$. On $0\le t\le49$, $f(t)<u_*=0.00397448$. On the $x$-interval $[38.26110,38.26111]$, $f((x-35)^2)>d_*=0.00397447$. The code auxsharp9.py isolates the roots of the derivative polynomial in three disjoint sign-changing brackets exhausting all its roots and checks the extremal heights with rational intervals. The independent Sturm computation for every $n$ is in symmetric_audit9.py. Since $1176\le x(70-x)\le1225$ on both intervals, each $|\omega_i|<(5/1176)u_*^n$, while $\omega_1>d_*^n/(100000\cdot1225)$.

By the coefficient formula at zero $a_1=[x^{2n}]F(x)^n/(70-x)^{2n+1}$. On the circle $|x|=R=126/5$ and for every root $v$, the derivative of $|x-v|^2/|70-x|^2$ in $\cos(\arg x)$ has the sign of $(70-v)(R^2-70v)<0$. Pair two of the six factors with the two denominator factors in the exponentiated quotient. These ratios attain their maximum at $x=-R$, as do the remaining four linear factors. The additional denominator costs at most $1/(70-R)$. Cauchy's coefficient bound gives
\[
 |a_1|\le \frac1{70-R}
 \left(\frac{\prod_v(R+v)}{R^2(70+R)^2}\right)^n<8102^n/44 .
\]

**Linear form.** For $m\ge2^{262144}$ put $h=4.0845$, $j=16.8746$, $s=20.9591$, $\Lambda=k\ln2-m\ln3$. Take $n$ the least positive odd integer with $2^{hn}\ge2m$, so $64000<n<\log_2(2m)/h+2$. If $k/m<25/16$, then $7\cdot3^{16}>8\cdot2^{25}$ and $\ln z\ge1-z^{-1}$ imply $|\Lambda|>m/128$. If $k/m>2$ then $\Lambda>m/4$. Otherwise $a=2k-3m\ge m/8$, $b=2m-k\ge0$, and $a+b\le m$. In this range $\Lambda=a\ln(4/3)-b\ln(9/8)$. Since $n$ is odd, $\omega_1>0>\omega_2$. For some integer $N$,
\[
 E=C(a\omega_1-b\omega_2)=Ca_1\Lambda+N .
\]
The comparisons $2(7.415)u_*<2^{-h}$ and $2(7.415)8102<2^j$ give $0<E<1/2$ and $C|a_1|<2\cdot2^{jn}$. If $N\ne0$, then $|Ca_1\Lambda|>1/2$, hence $|\Lambda|>2^{-40}m^{-j/h}$. If $N=0$ the normalizer cancels and $|a_1\Lambda|\ge a\omega_1>m d_*^n/(8\cdot100000\cdot1225)$. Use $8102/d_*<2^s$, $44/(8\cdot100000\cdot1225)>2^{-25}$ to get $|\Lambda|>2^{-73}m^{1-s/h}$. Both constants follow by inserting the upper bound for $n$ and using $2+2j+j/h<40$, $25+2s+s/h<73$. In either case the exponent is $j/h=s/h-1=168746/40845$.

The code auxsharp9.py checks these constants entirely by integer comparisons or directed rational interval bounds. From $X\le4m/(3\Lambda)$ in the positive cycle application and $1+168746/40845+74/262144<5.132$ we obtain the height assertion. Additional cancellations for the integral lead to separate results; no unspecified cancellation factor is used in these constants.

**Removing the threshold.** For each Round 7 continued-fraction row $[2^j,2^u]$, the original verifier supplies coprime $p,q$ with $q>2^u$ and $2\cdot2^u|q\theta-p|<1$. For any $m$ in that row, $|kq-mp|\ge1$, giving $m|q\theta-p|+q|k-m\theta|\ge1$. Hence $|\Lambda|=\ln(2)|k-m\theta|>1/(4q)>2^{-\mathrm{bitlength}(q)-2}$. Every row has $\mathrm{bitlength}(q)+2<73+4j$. For $1\le m<2^{14}$ the independently certified approximation $50508/31867$ gives $\mathrm{bitlength}(q)+2<73$. The 108 finite rows through $2^{262144}$ are checked in auxall9.py against the regenerated Round 7 certificates. This completes the bound over both signs and every positive $m$.

The backup comparison with weaker inputs (without the supplementary small-prime sieve) is reproduced by aux9.py. The verification of the possible factor two in the same rational integrals is in lucas9.md and lucas9.py.
