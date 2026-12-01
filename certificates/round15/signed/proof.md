# Signed three-multiplier finite certificates and reverse contraction

The finite calculation excludes every additional positive primitive integer
cycle of the odd-to-odd map $x\mapsto(3x-1)/2^{v_2(3x-1)}$ of span at most
$1.44$ through $m<2^{33554432}$. Its small-modulus exclusion has **no
span or gcd restriction**. The integer tested for a hypothetical cycle is
its least positive member.

## Contraction, signs and mean

Reflection identifies negative $3x+1$ cycles with positive $3x-1$
cycles. Multiplication around the latter gives
$2^{k/m}=(\prod_j(3-1/x_j))^{1/M}$. For a cycle excluding 1 all factors
are strictly between 2 and 3, so $2^m<2^k<3^m$. The minimum factor bounds
the geometric mean from below. Rearranging gives
$x_{\min}\le 1/(3-2^{k/m})$. Reduced $m=1$ has no allowable $k$.
Reduced $m=2$ forces $k=3$ and $x_{\min}<6$, since $8<(17/6)^2$.
The only odd candidates are 1, 3, 5. Directly 3 maps to 1, and 5 and 7
form a primitive two-cycle. This argument is independent of $g$.

Write $H_j=mK_j-jk-\min_i(mK_i-ik)$, with $H_j=i_j+me_j$,
$0\le i_j<m$, and $h_j=2^{H_j/m}, z_j=h_jx_j,\rho=2^{k/m}/3$.
The recurrence for $h_{j+1}/h_j$ gives exactly
$z_j=\rho z_{j+1}+h_j/3$. Summing gives
$$
\bar x\le\bar z=\frac{\bar h}{3-2^{k/m}}
\le\frac{m\bar h}{2^{k/m}\Lambda_-},
\qquad \Lambda_-=m\ln 3-k\ln 2>0
$$
by $e^t-1\ge t$. Iteration around the cycle gives $3(1-\rho)z_j$
as a convex average of forward $h$'s with weights
$(1-\rho)\rho^s/(1-\rho^M)$ at offset $s=0,\ldots,M-1$.
Consequently $x_{\max}\le z_{\max}\le2^{\mathrm{Span}}/(3-2^{k/m})$.
Also $3(z_j-z_{j+1})=h_j-3(1-\rho)z_{j+1}$. In the average on the right
the self-weight is $P_M=(1-\rho)\rho^{M-1}/(1-\rho^M)$. Removing it
makes a cyclic translation-average of total mass $1-P_M$. Thus
$$
|z_j-z_{j+1}|\le(1-P_M)(2^{\mathrm{Span}}-1)/3,\qquad
\operatorname{TV}(z)\le \tfrac23(1-P_M)\sum_j|h_j-c|
$$
for every real $c$, by subtracting $c$ before using the triangle
inequality and summing. At $M=1$ both sides of the last inequality
vanish. Each step of the base rank follows $i_{j+1}=i_j-k\pmod m$, with
$d_j=(i_{j+1}-i_j+k)/m$ and $\delta_{j+1}=d_j+e_{j+1}-e_j$.
The lifted state $y_j=2^{e_j}x_j=2^{-i_j/m}z_j$ then satisfies
$2^{d_j}y_{j+1}=3y_j-2^{e_j}$. On a centered reduced lap with $M=m$ in span below three by the banked order theorem, summation along
the shorter arc from the central height minimum gives
$|y_j-2^{-i_j/m}X|\le m(2^{\mathrm{Span}}-1)/6\le m/2$ for span at most
two, with $X=x_0$ at the root. The use of this shorter arc requires
$M=m$ or a centered reduced lap of $m$ consecutive positions.

For 17, the word starting at 17 is $1112114$. Subtracting the minimum
height gives the marks $2110100$ in that starting order. Rotating to the
minimum height starts at 91 and gives $0211010$. Its span is $17/7$
and its defect density is $4/7$. Its exponential excess exceeds $6/7$
since the unweighted mark excess sums to six and at least one positive
mark has positive rank. The cycles through 1 and 5 both have zero excess.

## Exact minimum computation and capped replay

Let $k_0=\lfloor m\log_2 3\rfloor$. Factoring $3^m-2^{k_0}$ and
bounding each summand of the geometric sum by $3^{m-1}$ gives
$x_{\min}\le m3^{m-1}/(3^m-2^{k_0})$. All smaller $k$ obey the same
bound. For every $1\le m<16384$, positive integer arithmetic computes the
maximum of these floors as 212,968,215 at $(m,k_0)=(16266,25781)$.

The separate C++17 program checks every odd possible least member up to
$H=1,500,000,000$. In each odd residue $r\bmod 65536$ test its first
16 *shortcut* steps. If at step $j$ the value at $r$ has fallen below
$r$ **and** $3^t\le2^j$ with $t$ odd branches, this holds also at
every $r+65536s, s\ge0$. Indeed they have the same parity prefix by
induction and the value difference is $3^t2^{16-j}s$. If a smaller
even value occurs, division by two reaches a still smaller odd member.
This rejects the entire residue. For each of the 48,385,614 further
odd starts in the 2,114 remaining residue classes, apart from the three
exact known minima 1,5,17, require strict descent within 4,096 odd
steps. Otherwise fail the certificate. All passed within 258 steps. The
checked unsigned operation guards against overflow before every
multiplication, and its largest resulting odd value was
74,650,739,643,179,983. No unchecked lifetime of any orbit enters the
argument. For any additional cycle $x_{\min}>H$. In particular
$2^{k/m}>3-1/H$, so $(2^{k/m})\ln 2>2.07$ and
$|k/m-\log_2 3|<10^{-9}$. The latter uses
$-\ln(1-u)\le u/(1-u)$ at $u=1/(3H)$ and $\ln 2>.693$. For
span at most two, distinct odd members give $m\le M\le\bar x\le
4/(3-2^{k/m})$, hence the sharper
$|k/m-\log_2 3|\le4/[m 2^{k/m}\ln 2]<2/m$.
Both guards are two-sided; on this side the rank rotation $2-k/m$
exceeds $2-\log_2 3$.

## Individual rows, absolute continued fractions, and the two budgets

For reduced $16384\le m<2^{20}$, $k<\lfloor m\log_2 3\rfloor$ implies
$x_{\min}< m/2.07<H$. The directed rational log interval and the
previous minimum filter leave only 107 rows. In each let $d\le
m\log_2 3-k$ be its positive directed lower approximation. Select the
least $\ell$ with $2\cdot3^\ell>100m/(69d)$. This dominates
$x_{\max}$ at span $1.44$, since $2^{1.44}<3$, and dominates
$m\bar h/(2^{k/m}\Lambda_-)$ whenever $\bar h\le3$. Indeed our
denominator exceeds $2.07d$ after cancelling $m$. For $2^j\le m
\le2^u$ in the 102 medium bands $20\le j<262144$ and 12 longer
bands $262144\le j<33554432$, each directed CF witness $P/Q$ has
$Q>2^u,\ (P,Q)=1$, and $2^{u+1}|Q\log_2 3-P|<1$. The integer
determinant $kQ-mP\ne0$ gives $ |m\log_2 3-k|>1/(2Q)$ on either
side. The imported and independently reproducible heights give
$2\cdot3^\ell>8\cdot2^u Q$, comfortably larger than $100m/(69d)$
with $d=1/(2Q)$. The finite scripts include native and pure-Python
generation of these heights and explicitly check the new cost conditions.

For width $1+\beta$, $\beta=.44$, the order theorem gives $M=m$.
A word of $\ell$ backward valuations fixes its terminal value modulo
$2\cdot3^\ell$: iteration is $2^{K_\ell}x_j=3^\ell x_{j-\ell}
-C$, and $x_j$ is odd. Thus all $m$ words are distinct when
$x_{\max}<2\cdot3^\ell$. The $N=\ell+1$ past phases split ranks into
at most $2N$ cells from shifted zeros and shifted endpoint ranks. Inside a cell only ranks less than or equal to
$\beta m$ can have a nonzero mark, which must be 1. Distinctness,
the fixed clocks, and uniform start entail
$$
\log_2 m\le\log_2(2N)+N(\beta+1/m).
$$
The width test uses $N/m<1/16$ and integral powers to refute this in
all 107 individual rows and all remaining bands. No exceptional
per-cell enumeration was necessary. In the 12 longest bands the least
conservative integer surplus is 43,029 bits.

For the unrestricted-mean tests choose one extra valuation, so the
number of mark positions is $N=\ell+2$. Encode terminal state from
the word and $\lfloor x_j/(2\cdot3^{\ell+1})\rfloor$. Its mean is
less than $1/3$ under $\bar h\le3$ and less than $1/5$ under
$\bar h\le1.8$; the geometric entropy bounds are respectively
1.082 and .8 bits. The base clock and 64 phase subdivisions require
at most $N+66$ cells. Write $v=\log_m g$. Uniformity and distinctness
give $\log_2 M=(1+v)\log_2m$; after subtracting cell and quotient
costs the conditional information required exceeds
$(1+v)(.314N+1)$ or $(1+v)(.32N+1)$, respectively. The finite program
verifies these inequalities first at $v=0$; for $v>0$, the left-side
information gain is $v\log_2m$, more than the claimed extra charge.
At the individual rows the smallest directed surplus above the second
and first budgets, respectively, is .790968 and .652968 bits. In the
102 medium bands the least corresponding surpluses are 1.345290 and
1.255290 bits. Thus the previously certified sign-independent transfer
and occupancy entropy bounds may be used from either side of the
critical slope. The long bands are needed for width only.
## Independent replay

Run `python signed/verify.py` from the archive root. The bounded C++17
minimum test needs no numerical libraries. Adding `--cf` regenerates the
medium and long rational-log tables. The companion
`python signed/bridge_python.py --all` verifies the same long bands from
Python without compiler or development headers. The 64-bit Linux GMP/MPFR
runtime is sufficient. The optional binary wheel gmpy2 accelerates the
large integer arithmetic. A half-gcd call proposes integer witnesses, and
the absolute inequalities and coprimality tests accept or reject them.
The default Python command verifies its first 393,509-bit-denominator
witness. The exact algebraic control program checks 122 further
positive rational words by arithmetic in the real number field generated
by the positive mth root of two. The centered variation comparison
isolates that root between consecutive multiples of $2^{-70}$.

The same Python module accepts `--seven` and `--seven --all` to
check the multiplier-seven short or full large-band table. Its fallback
loads the basic integer multiplication and gcd operations directly
from the installed GMP runtime, so the optional Python accelerator is
unnecessary.

All 102 medium and 12 long classical CF rows were regenerated in this
round and matched their stored tables byte-for-byte. In addition, the
header-free Python process independently regenerated all 42 long
multiplier-seven rows through $\log_2 m=4{,}194{,}304$. Its last rational
denominator has 4,194,599 bits.
The eight additional multiplier-seven bands through $\log_2 m=16{,}777{,}216$ were independently regenerated by `python signed/bridge_python.py --seven-extension --all`. The final rational denominator has 16,777,511 bits and the final entropy margin is 3,045,087 bits. Every row matched the native certificate exactly.
