# Explicit large-period bounds at all thirteen levels

Let M be the number of odd steps and K the halving count of a nontrivial positive integer classical cycle, with gcd(M,K)=1. Write X for the initial value in minimum-height rotation and beta for the largest raised rank divided by M (zero for an empty mask). Assume binary excess. Among cycles under consideration, K<2M. The following large-period certificate rules out beta≤2337/10000 for every M≥2^262144. The independent continued-fraction certificate in this archive treats the complementary range even at beta=1/3. Hercher's minimum period is unnecessary. Using independent paired shifts alone gives beta≤477/2500=0.1908 at the identical cutoff.

## Fiber leakage and sharpening in expectation

At level m let d_1,...,d_m be the absolute spacings between the two endpoints of its factors, each at most D−1. Every level is independent of the others. Within a Vandermonde block of order t, the t entries are uniformly sampled without replacement from {0,...,D−1}, and all t(t−1)/2 spacings are used. Every individual pair has the same two-coordinate marginal as uniform ordered distinct draws.

Put g=2^(−1/M). The pure geometric model for a mixed difference at J is a sign times X g^(J+sum minimum shift) times the product of 1−g^d over its spacings. Its absolute one-step difference gains a factor 1−g. For integers 0≤h≤M, concavity gives 1−g^h≥h/(2M). All ranks in these differences occur between 0 and M−1. The geometric one-step gap has absolute value at least X (product d_i)/(2^(m+2) M^(m+1)). The error in this gap is at most 2^m M by the rank curve estimate. If X≥C_r M^(r+1) with C_r=2^(2r+1), these inequalities give the same sign as the model and a gap of at least X (product d_i)/(2^(m+3) M^(m+1)), simultaneously for 0≤m≤r−1. In particular collisions of subset sums cause no problem: their combination has the displayed nonzero value on the geometric model.

For a higher level s≤r−1 the absolute mixed difference is at most X(D/M)^s+2^(s−1)M ≤2X(D/M)^s. Here 1−g^d≤d/M, and the height condition absorbs the rank error. Since M≥2D, terms after level m sum in absolute value to at most 4X(D/M)^(m+1). Given already peeled ranks, the possible value at level m is thus in an interval of width 8X(D/M)^(m+1). The number of possibilities at that level is at most

    1 + 2^(m+6) D^(m+1) / (product d_i).

At the last level it is at most one by strict monotonicity. Condition on all shifts before applying this counting bound to the uniform independent center ranks in a retained cell. Entropy conditional on the cell alone can only increase when the shifts are forgotten. For every integer h≥1 and one spacing d, the event d<D/2^h has probability ≤2^(1−h): its numerator, for fixed first point, is at most 2 (ceil(D/2^h)−1) and the denominator is D−1; ceil(D/2^h)−1=floor((D−1)/2^h). Consequently E log2(D/d)≤1+sum_{h≥1}2^(1−h)=3. Each conditional factor in the last display has log at most 7+m+log2 D+sum_i log2(D/d_i), since its positive nonconstant term is ≥1. The mean log fiber loss is therefore at most

    F_r = min(ceil(log2 product_{m=0}^{r−2}(1+2^(m+6)D^(m+1))),
              sum_{m=0}^{r−2} (7+4m+ceil(log2 D))).

This bound for the averaged entropy cost is smaller than the worst-case log fiber. No independence among the spacings at one level is needed.

## The probability space and one-step entropy

Use at most T=4(ell+1) phase cells of consecutive terminal ranks to determine the backward base proper valuation word and eligibility of each prior rank. For r≥2 put L=(r−1)D. Discard an entire cell of length n<(J+1)L and the last L positions in every other cell. N≥M−(J+1)LT ranks remain, and n/(n−L)≤1+1/J on every retained cell. Sample the cell with probability (n−L)/N, and then the r centers uniformly and independently from within its retained ranks. Every shifted position stays inside the original cell. For one eligible time, extend its centered binary mask on the cell (f−1/2) by zero on the integer line. Squared norm is n/4. For a level-m convolution, Plancherel and a uniform Fourier multiplier bound w_m give

    E |Delta_m f|² ≤ n w_m/[4(n−L)].

The finite sum over retained centers is bounded by the total sum on the integer line. For m≥1 the averaged kernel is zero at every center, by exchanging the two shifts in one pair (independent model) or transposing two of the sampled entries (Vandermonde model). Different levels are independent conditional on the cell. The leading bit has variance ≤1/4. Thus the conditional variance on an eligible cell is bounded by [1+(1+1/J)sum_{m=1}^{r−1}w_m]/4. On other cells the signed mark is identically zero. A uniform retained rank is eligible at each step with probability ≤beta M/N. The signed mark entropy summed over the ell steps is at most beta M ell h_r/N. Here h_r is a rational upper bound on the jitter estimate 0.5 log2[2 pi e(Var+1/12)].

For reference, in a Vandermonde block the shift t-tuple is sampled independently uniformly with replacement first. Put z_j=exp(2πi xi u_j). The unconditioned squared magnitude of det(z_j^k)_{0≤k<t} has expectation t! det(E[z^a conjugate(z^b)])_{0≤a,b<t}, by expanding the two alternating determinants and reindexing their permutations. The latter determinant is at most 1 by Hadamard since it is a positive-semidefinite Gram matrix with ones on the diagonal. Repeated u_j give zero. Conditioning on distinct u_j costs D^t/(D)_t. Tie-free samples can have equal z values at some frequencies, in which case the Fourier multiplier vanishes there; the factors in physical rank still have nonzero spacings. The total level-m order is the sum of triangular t(t−1)/2 across independent blocks. The program minimizes the product of the bounds t! D^t/(D)_t over these partitions by a finite recurrence. For the independent-pairs model all t=2.

## The slab constants

Put j=floor(log2 M), j0=262144, theta0=792481/500000<log2(3) and D=J=16384. If r=1 use X<C_2 M³; for r=2,...,12 use C_r M^(r+1)≤X<C_(r+1) M^(r+2); for r=13 require only X≥C_13 M^14. In the last case Rhin's explicit all-height 13.3 estimate, combined with the height bound, gives X≤(4/3) M(2M)^13.3 <2^14 M^14.3. For r≤12 put p=r+2, c=2r+3; for r=13 put p=14.3, c=14. Then X<2^c M^p. Choose

    ell = ceil([p(j+1)+c+r+2]/theta0).
    E_r = [p+(p+c+r+2+theta0)/j0]/theta0.

We have 3^ell>2^(r+1)(X+M/2), because M/2<2^c M^p, and ell≤E_r j. Thus a signed sum of the integer normalized values is recovered from its residue mod 3^ell when the cell and all its marks are given. For r=1 use the ordinary distinct-factor entropy inequality at 2*3^ell>x_max (x_max≤X+M/2), which needs no assumption of rank monotonicity.

Put tbits=ceil(log2(40j0)), eta=1−2^(−20). For j≥j0 we have T≤40j, log2 T≤tbits*j/j0, N≥eta M, and log2 N≥j−1. The T bound uses E_r and the integer test at j0 in the program. The log bound follows from 40j0≤2^tbits and (1+1/j0)^j0<3<40j0, by induction on j. The N bound uses (J+1)12D*40*j0*2^20≤2^j0 with (j+1)/j≤2 thereafter. Hence for every r≥2 the strict gap (left entropy lower bound minus upper bound) is at least j times

    r − [r(1+tbits)+F_r]/j0 − beta E_r h_r / eta.

For r=1 the corresponding difference divided by j is at least 1−tbits/j0−beta(E_1+1/j0), from the distinct-factor inequality. The program proves these constants positive as exact fractions on all thirteen slabs. Every decimal in the last column of effective7.out is rounded downwards after exact computation. There is at least a 490-bit gap at the base j0 for beta=0.2337, and the gap grows proportionally with j. All constants in the entropy power comparisons use the proved upper bounds pi<355/113 and e<271829/100000. The numerical printed eigenvalue or floating-point root calculations are never used.

## Signed alternants and the stronger all-period constant

The same thirteen full-peeling slabs give beta≤2449/10000 unconditionally, with D=32768, J=16384 and j0=262144. The closest slab is r=12, whose remaining entropy gap exceeds 353 bits. This variant uses the additional determinant described next. Its proof uses the conservative worst-case fiber bound, with D replaced by 2D, and trims L=2(r−1)D. No average spacing estimate is needed for its dependent factors. The same two-power finite period bridge applies.

Draw U_i=A_i−B_i independently, where A_i,B_i are independent uniform in {0,...,D−1}. Draw conditional on U_i nonzero and their absolute values all distinct. A single difference has point masses at most 1/D, so the union bound on zero and signed equalities shows that the conditioning event has probability at least 1−t²/D. On the circle put z=exp(2πi xi). The symbol is det(z^(j U_i)−z^(−j U_i))_{i,j=1}^t, translated by the fixed monomial with exponent t(t+1)(D−1)/2. This translation puts all its shifts in [0,2t²D] and has modulus one on the circle. Changing the sign of any U_i reverses the determinant without changing the conditional law. Thus every such level has conditional mean zero at each center.

Set x_i=z^U_i. Repeated use of (x^(j+1)−x^(−j−1))/(x−x^(−1))=(x+x^(−1))(x^j−x^(−j))/(x−x^(−1))−(x^(j−1)−x^(−j+1))/(x−x^(−1)) shows that division by x_i−x_i^(−1) leaves a monic polynomial of degree j−1 in x_i+x_i^(−1). Applying the Vandermonde determinant formula leaves the product of the t factors x_i−x_i^(−1) and the t(t−1)/2 pairs (x_j−x_i)(1−(x_i x_j)^(−1)). These t² binomial factors have spacings 2U_i and U_j±U_i, all nonzero under the conditioning and of absolute value at most 2D. Extreme exponents of the product are attained uniquely when all factors take their extremal term. Its actual translated support fits in [0,2t²D] by the determinant expansion. Thus the product analysis of peeling applies to this translated symbol. Products of independent such blocks use a total shift range at most 2mD at degree m.

The unconditioned squared determinant expectation equals t! times the determinant of the one-row Gram matrix. Its jth diagonal is 2−2 E cos(4πj xi U_i)=2−2|E exp(4πi j xi A_i)|²≤2. Hadamard's inequality bounds the expectation by 2^t t!. After conditioning the spectral cost is ≤2^t t!/(1−t²/D). Dynamic programming optimizes products of these costs for blocks of degree t² and the ordinary Vandermonde costs of degree t(t−1)/2. In the output row a negative t denotes signed alternant size |t|, a positive t denotes the ordinary determinant size. All effective positive margins are exact rational assertions.
