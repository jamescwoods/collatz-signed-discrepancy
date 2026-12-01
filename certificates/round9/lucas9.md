# An exact Lucas cancellation in the stronger symmetric integral

For odd $n\ge1$ write $(Q,J_1,J_2)$ for the triple in symmetric_audit9.md after multiplication by $70\,2^n L$, where $L=\operatorname{lcm}(1,\ldots,2n)$. Then $Q$ is even and $J_1,J_2$ are both odd precisely when $n+1$ is a power of two. Thus one can divide the triple by $\Delta_n=2$ for every odd non-Mersenne $n$. Set $\Delta_n=1$ at the other indices. This is a sufficient division, with an exact classification of whether its prime is available. A larger actual gcd, such as 112 at $n=5$, is possible. This specific deletion satisfies $1\le\Delta_n\le2$ and contributes at most one bit.

Let $F(x)=(x-28)(x-42)(x-30)(x-40)(x-35)^2$. Symmetric partial fractions express the integrand as an integer polynomial plus $\sum_{j=1}^{2n+1}a_j(x^{-j}+(70-x)^{-j})$. The polynomial is integral since both denominators are monic up to sign. It is invariant under $x\mapsto70-x$ by uniqueness; its coefficients after translation by 35 remain integers and all odd-degree terms are zero. Its primitive from $35$ consequently has only odd denominators. Its scaled contribution to both rational parts is even.

For $0\le h\le 2n$,
$$a_{h+1}=[x^{2n-h}]F(x)^n(70-x)^{-(2n+1)}.$$
The polynomial $F(8X)/128$ is integral and reduces to $1+X$ modulo 2; factor each of the six linear factors at $8X$ to see this directly. The power series $(35-4X)^{-(2n+1)}$ has odd denominators and reduces to 1. Therefore
$$
U_h=2^{n+1-3h}a_{h+1}=[X^{2n-h}](F(8X)/128)^n(35-4X)^{-(2n+1)}
\equiv {n\choose 2n-h}\pmod2 .
$$
In particular $U_h$ has nonnegative 2-adic valuation. Since $L$ is even the common log coefficient $70\,2^nL a_1=35LU_0$ is even.

For $h>0$ each primitive term at endpoint $v\in\{35,40,30,42,28\}$ has, up to sign, scaled value $35(L/h)U_h(8/v)^h$. Every such term is 2-integral. Put $H=2^{\lfloor\log_2(2n)\rfloor}$. Only $h=H$ can make $L/h$ odd (for every other $h\le2n$, $v_2(h)<\log_2 H$). Among the endpoints only $v=40$ has $8/v$ odd in the 2-integers. It occurs once in each of the two integrals and all the other contributions are even. Thus both integer rational parts have parity $\binom n{2n-H}\bmod2$. Write $H=2^e$ and $n=2^{e-1}+d$, $0\le d<2^{e-1}$. In $\mathbb F_2[X]$, $(1+X)^n=\prod_{j:n_j=1}(1+X^{2^j})$. Thus the binomial at $2d$ is odd precisely if every one-bit of $2d$ is also a one-bit of $n$. For $e\ge2$, $d$ is odd. Starting at bit zero of $d$ and inducting forces every bit of $n$ below $e$ to be one. Conversely this pattern works, giving $n=H-1$. For $e=1$, $n=1$ satisfies the same identity. This proves the assertion.

The proof checks a 2-adic parity only after the common triple is known integral; endpoint denominators with odd prime factors cause no issue. The all-period height proof remains valid whether or not this bounded saving is taken. For a separate linear-in-$n$ gain in the six-factor integral see prime9.md.
