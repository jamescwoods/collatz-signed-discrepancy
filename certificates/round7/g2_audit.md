# A twelve-term order-six kernel with spectral cost tending to twelve

Let each U_i be the difference of two independent uniform samples from 0,...,D−1. The U_i for i=1,2,3 are independent before conditioning. For x_i=z^{U_i} at a unit complex z, the six-binomial product

    ∏_{i<j}(x_i−x_j) ∏_{i=1}^3(x_i²−∏_{j≠i}x_j)

equals the alternant on exponents (6,2,1) minus the alternant on (5,4,0). Each alternant has six signed monomials; the polynomial identity follows by multiplying, as independently checked in three formal indeterminates. All binomial spacings are nonzero unless some U_i=U_j or some 2U_i=U_j+U_k. The probability of each of these six bad events is at most 1/D, by fixing two variables and the largest atom of the third. A bad triple makes the polynomial vanish identically. After translating the support by 9(D−1) all shifts are nonnegative and at most 18(D−1). The six spacings are at most 4(D−1) in absolute value. The uniformity of the law under permutations of U and alternation give mean zero after conditioning. The translated kernel therefore meets the peeling and variance hypotheses after increasing the permissible shift diameter accordingly.

Write x=πξ, z=exp(2πiξ) and s_j=E[z^{jU}]=|D⁻¹∑_{u=0}^{D−1}z^{ju}|² in [0,1]. Write a,b,c,d,e,h for s_1,...,s_6. Expanding both determinants and grouping permutations shows that each determinant energy equals 6 times its three-by-three Gram determinant. The two self-Gram determinants are both
    A=1−a²−d²−e²+2ade≤1−a².
The cross-Gram determinant is
    C=det[[a,b,h],[c,b,b],[d,c,a]]
     = b(a−c)²+(h−b)(c²−bd).
Thus the unconditioned energy is exactly 12(A−C).

Here is a frequency-uniform bound for the actual finite D law. Put u=1/D≤1/32. Whenever a≥u, the formula a=sin²(Dx)/(D² sin²x) implies sin²x≤u. The double-angle and triple-angle formulas therefore yield
    b ≤ a/(1−u) ≤ (1+2u)a,
    c ≤ a/(1−4u/3)² ≤ (1+4u)a.
For the first use |sin(2Dx)|≤2|sin(Dx)| and for the second |sin(3Dx)|≤3|sin(Dx)|. The last inequality follows since (1+4u)(1−4u/3)²−1=u(4/3−80u/9+64u²/9)≥0. At sin x=0 use the continuous extension. Applying the same estimate at frequency 2ξ shows h≤(1+4u)b whenever b≥u.

If b≥h then C≥b(a−c)²−bc²=ba²−2abc. For a<u, A−C≤1+2u. For a≥u,
    A−C ≤ 1−a²+(1+2u)(1+8u)a³ ≤ 1+11u,
since 16u²≤u and a³≤a²≤1. If h≥b then C≥−(h−b)bd. For b<u, this is at least −u; for b≥u it is at least −4u. Consequently for every frequency and D≥32 the unconditioned spectral energy is at most 12(1+11/D). Dividing by the nonresonance probability yields the conditional bound 12(D+11)/(D−6). When D tends to infinity, averaging the squared polynomial on the circle approaches 12 on generic frequencies (and equals 12 in the Haar-iid model). There is no claim that 12 bounds the conditioned finite-D energy exactly.

The archive program g2_audit.py independently verifies the three-variable factorization, cross-Gram formula against 11 exact complete triple-laws, 77 exact rational frequency/width checks, and the conditioning bound. As a coarser check, the Gram inequality (b+c)²≤2(1+a) gives the unconditioned universal bound 16 even before using the Dirichlet formula.
