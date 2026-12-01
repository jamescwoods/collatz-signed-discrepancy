# Entropy of integer signed marks on a finite interval

Let the cyclic rank set have M elements. The chosen backward phase
partition has T ordinary interval cells after cutting at rank zero. At a
fixed time each cell is entirely eligible or entirely ineligible; in
the latter case all its marks vanish. Exactly B ranks are eligible. Among
these the number of ones is a, with alpha=a/B; when B=0 the entropy is
zero. These counts can be read at any past time because translation
permutes ranks. No periodic extension of a phase cell is assumed.

Suppose every level uses only shifts in [0,L]. In a cell C of length n,
retain the first n'=max(0,n−L) possible base positions. Thus N=sum_C n'
is at least M−TL. The sampled cell has weight n'/N. Within it every
level has its own independent choice of uniform retained base position
and its own independent random shifts. At level zero the value is f(J)
where f is the given time's bit. Every other level m is a finite signed
shift kernel Q_m with integer coefficients summing to zero. Its law is
unchanged by overall sign reversal, and its frequency multiplier obeys
E|Q_m(exp(i theta))|² ≤ kappa_m. Write kappa_0=1. All these assertions
hold *before* fixing the sampled shifts; the separate reconstruction
lower bound can still condition on those shifts.

**Moment bound including the boundary.** For any real c, define g on Z
to be f−c inside C and zero outside. For every retained J all sampled
positions lie in C, so (Q_m g)(J)=(Q_m f)(J) for m≥1. If A_m is this
level's value, then its mean conditional on C is zero by sign symmetry,
even conditionally on J. Thus

    n' Var(A_m|C) = sum_retained_J E[(Q_m g)(J)^2]
      <= sum_all_Z E[(Q_m g)(J)^2]
      <= kappa_m sum_C (f−c)^2.

The last inequality follows by expanding |sum_n g_n exp(i n theta)|²
and integrating on the unit circle. The integral of exp(i k theta) is
zero at every nonzero integer k; the multiplier of any fixed shift
kernel is Q_m or its complex conjugate. These are finite trigonometric
polynomials and all expectations are finite sums. This supplies the
exact finite-interval boundary inequality, including cells with a single
retained rank. For example choosing c=1/2 bounds the level variance by
kappa_m n/(4 n') where n'>0. A cell ratio need not be close to one.

For level zero, n' Var(f(J)|C) is at most sum_C (f−c)^2 since the mean
minimizes squared error. Different levels are independent given C,
so all their conditional variances add, including level zero. Choose
c=alpha and sum over eligible cells. The numerator sum of variances
of W (the sum of all levels) satisfies

    sum_eligible n' Var(W|C) <= B alpha(1−alpha) sum_m kappa_m.      (V1)

The right side includes the originally discarded neighboring positions
exactly once per level across disjoint cells. On ineligible cells W=0.

**Two entropy bounds.** Let H be in bits. For any integer W of finite
support, adding independent uniform jitter on [−1/2,1/2] changes
discrete entropy into differential entropy exactly by integrating the
piecewise constant density. Its variance is Var(W)+1/12. Nonnegativity
of relative entropy against the Gaussian density with this mean and
variance gives H(W)≤g(Var(W)), where
g(v)=(1/2)log2(2 pi e (v+1/12)). Relative entropy is nonnegative by
log(u)≤u−1. The function g is increasing, concave and g(0)>0. If S
eligible retained ranks survive, add B−S dummy weights of variance 0
to the Jensen bound. Dividing by N in (V1) gives

    H(W|C) <= (B/N) g(alpha(1−alpha) sum_m kappa_m).                (V2)

There is a more precise finite-support bound. If Q_m has l1 norm at
most l_m (even upper bounds may be used), its value on bits lies
between −l_m/2 and l_m/2, because its positive and negative coefficient
masses are equal. With A=(sum_{m≥1} l_m)/2, W can range only over
−A,...,A+1. For 0<t<1 assign probability proportional to
t^{((2w−1)^2−1)/8} to those integers. The exponent takes each
triangular number j(j+1)/2 twice for j=0,...,A. Its normalizer is
Z=2 sum_{j=0}^A t^{j(j+1)/2}. By nonnegativity of relative entropy,

    H(W|C=c) <= log2 Z − log2(t) E[((2W−1)^2−1)/8 | C=c].

Now (f(J)−1/2)^2=1/4 identically; independence and conditional
zero mean make every cross term involving the other levels vanish.
Consequently the conditional expectation in the last display is
(1/2) sum_{m≥1}Var(A_m|C=c). Sum this inequality over eligible
cells and apply the zero-padded bound above with c=alpha. Since
S≤B and log2 Z>0, one obtains

    H(W|C) <= (B/N) [log2 Z − (log2 t)/2 · alpha(1−alpha)
                                             · sum_{m≥1} kappa_m].   (V3)

This bound treats the imbalance of 0/1 values in arbitrary masks
directly. For a uniform statement use alpha(1−alpha)≤1/4. Both (V2)
and (V3) apply at each time. Conditional Shannon subadditivity sums
them over the common window with no independence-in-time assumption.

**Paired shifts.** With independent uniform u,v in an interval of D
integers and phi_D(theta)=E exp(i theta u),

    E|exp(i theta u)−exp(i theta v)|² = 2 (1−|phi_D(theta)|²).

The diagonal case u=v contributes zero. Conditioning on distinctness
therefore multiplies this bound by D/(D−1); independent pairs multiply
their moment bounds. For m paired differences kappa_m≤(2D/(D−1))^m
and l_m≤2^m. Overlapping shift sums or cancellation of coefficients
only decrease this l1 ceiling. For limiting D→infinity, rational
choices t=1/3,4/7,23/30 in (V3) give respectively H_2<1.81129,
H_3<2.44777, H_4<3.00053 for the coefficient of B/N. The verifier
uses exact outward dyadic logarithm intervals. Rank one is simply a
binary variable with entropy at most one.

**Vandermonde blocks.** For t distinct uniform sample offsets from D
positions (sample iid first) use the determinant with rows
(1,z^{u_i},...,z^{(t−1)u_i}). Its product formula has t(t−1)/2
difference factors. It changes sign when two rows are exchanged.
Expanding the determinant twice and using independent iid rows gives
E|det|²=t! det Gamma, where Gamma_{ab}=E z^{(a−b)u} for 0≤a,b<t.
Indeed terms indexed by the two permutations group by their relative
permutation; the t! terms for each relative permutation have identical
products of moments and sign. Gamma is a Gram matrix of unit vectors,
so 0≤det Gamma≤1 by Gram–Schmidt. Repeated samples make the unconditioned
determinant zero. Hence conditioned on distinctness the block constant
is kappa≤t! D^t/(D)_t, where (D)_t=D(D−1)...(D−t+1); its l1 norm is
at most t! by determinant expansion, even if signed support positions
coincide. Multiplying independent blocks multiplies both bounds. The
same zero-padding and entropy inequalities (V1)–(V3) apply using those
constants. The positivity and peeling of the product signed kernels
are separate from the second-moment argument.

**Finite tests.** variance7.py evaluates exact probabilities of signed
levels on actual finite intervals for adversarial masks at D=2,3 by
the integer multiplicities of shift polynomials. Their independent sums
are convolved. An independent calculation uses the averaged Laurent
polynomial 2D²−2|sum_{0≤j<D} z^j|², whose integral against the squared
zero-padded transform gives the full-line energy after division by
D(D−1). Direct expansion over all ordered pairs checks the first levels.
The covariance recursion in a second implementation tests D=3,11,17 up
to level 12, with explicit finite boundaries and no periodic continuation.
These tests include an alternating sequence, a period-three sequence,
a block, a reproducible irregular sequence, and periodically extended
rank masks of named rational cycles. The extensions are solely tests of
the finite-array inequality. No new orbit is inferred. At D=2 the
alternating mask is intentionally pathological: the entropy can approach
r bits, and discarding the conditioning factor D/(D−1) would give a
false proof. The output reports certified dyadic entropy brackets, and
short binary masks are also exhaustively enumerated.
