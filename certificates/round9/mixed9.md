# A cubic Vandermonde with two different rank scales

On the four-level partial slab 4≤p<5, the reduced-lap lower rank coefficient improves to

    L_4(p)=p−1+(5−p)/3=(2p+2)/3.

The Gibbs/bit cost still uses signed term count 13 and the same limiting second moment. Combining this with the original Round 8 full-sheet inequalities gives b>M^(4/3) and even b>M^1.336 at unrestricted span ≤4/3 for every sufficiently large primitive positive rational row. The attached standalone-profile script mixed9.py uses geometry9.py and certifies this without the multi-time refinements, which can be combined separately. The p range and asymptotic BLS onset are unchanged.

Set a=(5−p)/3∈(0,1/3]. Use the short return (h,T) of geometry9.md with h≤m^a, |T|≤m^(1−a). Let U,V be independent differences of iid uniform draws from {0,...,D−1}; let x=z^(hU), y=z^V and put P=(x−1)(y−1)(x−y). Multiply by a common, sample-independent shift z^L, L=3D(h+1), so all rank offsets are positive. Multiply by an independent fair sign. Condition on U,V nonzero and hU≠V; the excluded probability is at most 3/D and on the excluded event the polynomial vanishes. The largest rank shift is O_D(h). The spacings of the three factors have absolute values |hU|, |V|, |hU−V|. Their product is comparable to h² with constants depending on D: if h>2D the third magnitude is at least h/2, and for h≤2D nondegeneracy supplies a positive D-dependent comparison. On the geometric model f=2^(-1/m), |P(f)| is accordingly comparable to h²/m³ and its model spacing across successive base ranks is at least c_D Xh²/m⁴.

**Cost.** For a unit z, a_j=E x^j and b_j=E y^j are real numbers in [0,1], since the base law is the difference of two independent uniform draws. Independence of x,y and expansion of (2−x−x^{-1})(2−y−y^{-1})(2−x/y−y/x) yield exactly

    E |P|² =6−4a_1(1−b_2)−4b_1(1−a_2)−2(a_2+b_2+a_2 b_2) ≤ 6.

The conditional energy is ≤6/(1−3/D), uniformly at every frequency and for every h. The polynomial has at most six signed monomials, by the unit-column Vandermonde determinant on (1,x,y). The translation has modulus one. At every past time all centers still use actual values of the centered-lap historical bit field and the original terms from the other levels. The independent overall sign makes the last level mean zero at each individual cell, without requiring identical x,y distributions. The same zero-extended Plancherel and Gibbs estimates apply with a limiting total energy budget 13 and 13 binary signed terms. The optional multi-time Gibbs encoding uses the same second-moment constraint at each time.

**The smaller error and the seam.** First remove O_D(h) ranks from each right boundary so all support lookups lie in the cell. After deleting the first factor x−1, the other two factors and the common shift have at most four monomial offsets l (possibly repeated), each of form L+A h+B with A,B in finite D-dependent sets. For each possible l, delete the base ranks i for which the centered representative of i+l is within D|T| time steps of either end of the centered lap. There are O_D(1) possibilities for l, hence O_D(|T|) total deletions; all deletions amount to o(m). Now in each of the four translated single differences the two actual lookups are exactly U T time steps apart, on the centered lap (U and T may have either sign). Write j' for the time at rank i+l. The actual first difference equals

    f^(i+l) (f^(h U)−1) X + O_D(|T|+h).

Indeed the error is bounded by comparing z_(j'+UT) with z_(j'), using |z_(j'+UT)−z_(j')|≤D|T|, and |z_(j')−X|≤m, |f^(hU)−1|≤O_D(h/m). Negative hU causes no difficulty because all final offsets are nonnegative and |hU|/m tends to zero. Add these four differences with their signs. The top geometric error is O_D(m^(1−a)+m^a)=O_D(m^(1−a)). The sparse centers after seam deletion cause no spectral loss after cell weighting, as shown in geometry9.md.

**Fiber.** The first two levels have O_D(m^o(1)) ambiguity because h²≤m and p≥4. At level two the higher cubic amplitude is ≤O_D(X h²/m³ +m). The order-two adjacent model spacing is ≥c_D X/m³, so its rank count is O_D(1+h²+m⁴/X). With all lower ranks given the last count is ≤O_D(1+m^(5−a)/(Xh²)). Thus total fiber is m^o(1) O_D(1+h²+m^(5−a)/X)≤m^(2a+o(1)). The four uniform centers give reduced rank entropy at least (4−2a−o(1)) log₂ m, as claimed. At p=5 the prior full bound applies. mixed9.py verifies the mixed-marginal identity for 280 exact cyclic settings and the limiting full-denominator envelope by halfplane intersections.
