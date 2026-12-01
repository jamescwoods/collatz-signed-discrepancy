# Stationary points, rational primitives and quadrature

Write $t=(x-35)^2$, $F=t(t-25)(t-49)$, $G=F/(1225-t)^2$. The normalized integrand is $G^n/(1225-t)$. Keep the endpoints $t=0,25,49$ in every comparison. In particular $t=25$ is a zero stationary point of the full integrand for $n>1$; the two nonzero extrema described below are the ones that govern its absolute size. The endpoint $x=35$ is stationary because $t=(x-35)^2$, and the endpoints with zeros of order $n$ are stationary when $n>1$.

**Sturm.** Away from the zeros of $F$, the remaining factor in the derivative is
$$ T_n=n[(1225-t)F'+2F]+F=(1-n)t^3+(3675n-74)t^2+(1225-180075n)t+1500625n. $$
For $n\ge2$, the sequence is $T_n,T_n'$ and the following negative remainders:
$$
\frac{-2[(12965400n^2+1801)t-324135000n^2+2160900n-45325]}{9(n-1)},\qquad
\frac{-1944810000(n-1)(155584800n^4+21609n^2+2n+1)}
{(12965400n^2+1801)^2}.
$$
These identities follow by polynomial division. The signs at $0$ are $+,-,+,-$ and those at 49 are $+,+,-,-$, giving two distinct nonzero extrema by Sturm. At $n=1$ the degree drops by one, giving signs $+,-,+$ and $+,+,+$. For the amplitude $G$ itself use the cubic $T_\infty=-t^3+3675t^2-180075t+1500625$ in the same Sturm procedure. Direct sign changes bracket the two roots in $(10,11)$ and $(38,39)$ for all $n\ge1$ and $T_\infty$. Uniformly in $n$ its positive-interval and negative-interval peak absolute values are bounded by $0.003975^n/1176$ because of the simpler limiting-profile majorant; the program encloses every limiting-profile extremum to better than $10^{-9}$ and checks the majorant by interval arithmetic. The separate quantile lower bound $G>0.003970$ on $10.5\le t\le10.7$ is certified by 200 rational subintervals of length 0.001.

**Exact arithmetic at $n=1,3,5$.** Set $u=x-35$, $D=1225-u^2$. Expand $[(1225-D)(1200-D)(1176-D)]^n$ in $D$. Negative-power terms are integrated by
$$
I_1(u)=\log((35+u)/(35-u))/70,\quad
I_j(u)=\frac{u}{2450(j-1)D^{j-1}}+\frac{2j-3}{2450(j-1)}I_{j-1}(u)\quad(j\ge2).
$$
Differentiation verifies the recurrence and each primitive vanishes at zero. Integrate the nonnegative powers by the ordinary binomial theorem. Use endpoints $u=0,5,7$, differences at consecutive endpoints, and the common scale $70\,2^n\operatorname{lcm}(1,\ldots,2n)$. The output gives the exact integral triple as (common log coefficient, first rational part, second rational part) with positive coefficients for both logs. The gcd of this actual triple is respectively 1,1,112. At $n=1$, a separate 100-decimal-digit Gauss–Legendre computation of both integrals matches the closed forms to absolute error below $10^{-58}$. The quadrature is a numerical diagnostic; every inequality used for the theorem is certified with integers or rational intervals.

At $n=31$ the symmetric triple has gcd exactly one, at $51$ it has 164, at $101$ it has 32 and at $193$ it has 10. These finite observations neither prove nor disprove asymptotic exponential cancellation in that family. The proved exponential deletion in prime9.md applies to the distinct six-factor integral; the effective symmetric bound only requires the unmodified scaling.
