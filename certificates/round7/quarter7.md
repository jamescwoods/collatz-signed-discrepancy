# An all-period 5/4 exclusion using Rhin only

On every nontrivial positive integer 3n+1 cycle with coprime counts of odd terms and halvings the shift-invariant span is strictly greater than 5/4. The main effective7.md argument at thirteen levels, the original all-height 13.3 logarithmic form, and the same finite continued-fraction bridge apply. Two changes make the additional width possible: a sixfold difference with twelve signed terms and one power subslab that recovers a fraction of the last rank's information. The independent files g2_audit.py and g2_audit.md also verify the determinant and a stronger constant than used here.

## An order-six block of cost thirteen

Let A_i,B_i (i=1,2,3) be independent uniforms on {0,...,D−1}, U_i=A_i−B_i and x_i=z^U_i. Use the polynomial

    K(x)= ∏_{i<j}(x_i−x_j) ∏_i(x_i²−x_jx_k)   ({i,j,k}={1,2,3}).

In the second product j,k are the two complementary indices for each i. Draw conditioned on U_i≠U_j and 2U_i≠U_j+U_k for the six associated constraints. Each event has probability at most 1/D by conditioning on the other two U's, using max P(U_i=q)≤1/D; in each relation at least one coefficient has absolute value one. Hence the discarded mass is at most 6/D. Every discarded tuple gives K=0. Translate K by the fixed monomial z^(9(D−1)), putting its support inside [0,18(D−1)] since it is homogeneous of degree 9. Each of the six binomials has spacing at most 4D and, under the conditioning, nonzero. Permuting two labels reverses its sign and preserves the drawing law. Thus the mean symbol is zero, even on the finite cell. Products formed from the other two kinds of blocks and this one have support in [0,4mD] at degree m. Total coefficient absolute weight is at most 2^m from the binomial product. These observations suffice for the height/rank estimate and finite-interval variance proof.

Let det[a,b,c] denote det(x_i^s) with successive column exponents s=a,b,c. Expansion gives K=det[6,2,1]−det[5,4,0]. For example inside each determinant the six monomials are its permutations with signs; expansion of the factored form gives exactly these two signed orbits, as checked in g2_audit.py. At frequency xi put x=πxi and s_j=|phi_D(j xi)|², where phi_D(t)=D^(−1) sum_{v=0}^{D−1} exp(2π sqrt(−1) t v). These are all real in [0,1] and E z^(jU_i)=s_j. Write a,b,c,d,e,h=s_1,s_2,s_3,s_4,s_5,s_6. Determinant averaging as in effective7.md gives the exact unconditional energy E|K|²=12(A−C). The two self-Gram determinants are both A and the cross determinant is C, since the two triple exponent sets are reflections of each other. Directly,

    A=1−a²−d²−e²+2ade ≤ min(1−a²,1−d²),
    C=det[[a,b,h],[c,b,b],[d,c,a]]
     =b(a−c)²+(h−b)(c²−bd).

If h≥b then C≥−b(1−b)d≥−d/4, so A−C≤1−d²+d/4≤1+1/64. If h≤b then C≥ba²−2abc. In particular a≤1/32 gives A−C≤1+2a≤17/16. Suppose instead that a>1/32. The formula a=sin²(Dx)/(D² sin²x) implies sin²x<32/D². When sin x≠0, a>0 ensures sin(Dx)≠0. Using sin(3x)=sin x(3−4sin²x) yields

    c/a ≤ [3/(3−128/D²)]² ≤ 101/100   (D≥128).

The zero-denominator cases extend by continuity. Therefore C≥−(51/50)ba²≥−(51/50)a² and A−C≤1+1/50. All three cases give E|K|²≤13. After conditioning the uniform multiplier bound is 13D/(D−6). The independent audit establishes the still sharper 12(D+11)/(D−6), which is unnecessary in this certificate.

## Last two slabs

Use D=32768, J=16384, guard width 4D, j0=262144, beta=1/4 in the proof of effective7.md. Dynamic programming includes independent degree-six blocks of cost 13D/(D−6). Degrees 1 through 11 (counting the leading term as one level) use unchanged slabs ending at C_(r+1) M^(r+2).

At r=12 reduce the upper height to M^(55/4); this exceeds C_12 M^13. At r=13 use two subslabs. On X≥C_13 M^14 ordinary full peeling applies. In between, where M^(55/4)≤X<C_13 M^14, the first twelve centers (m=0 through m=11) satisfy the original gap-based fiber bounds: X≥C_12 M^13 supplies all their adjacent-gap lower bounds. The upper bounds on the absolute mixed differences, including the m=12 tail at the prior steps, hold since 2^11 M≤X(4D/M)^12. Thus levels m≤11 contribute the same finite fiber factor product as in full r=13.

For the last center (m=12), the actual signed contribution lies within 2^11 M of the geometric mixed-difference model. Its model values on successive ranks have a fixed signed gap with magnitude ≥X/(2^14 M^13), regardless of collisions among the shifts, since the sixfold, signed and ordinary determinant factors all have nonzero integer spacings. A specified final value therefore leaves at most

    1 + 2^26 M^14 / X  ≤  2^27 M^(1/4)

choices. This costs at most j/4+28 bits with j=floor(log2 M). Subtract exactly this amount in the intermediate slab, which uses the upper power 14 and constant log2 C_13=27. The explicit ceiling on entropy is 5.701 bits for r=13, 5.477 for r=12. The exact differences at the base j0 computed in quarter7.out exceed 30242 bits (r=12), 40263 bits (intermediate r=13) and 35120 bits (full r=13); the rest have larger margins. All margins extend linearly to every j≥j0 by the same monotonicity comparisons as in effective7.md. The finite-range proof and sieve complete all smaller periods. This proof uses no Padé improvement and no minimum-period theorem of Hercher.
