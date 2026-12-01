# A six-difference, 12-monomial block

Independently choose three triangular offsets U_i=A_i−B_i, A_i,B_i
independent uniform on {0,...,D−1}. Write x_i=z^{U_i}, |z|=1, and

    Q = prod_{i<j}(x_i−x_j) · prod_{i}(x_i²−x_j x_k),  {i,j,k}={1,2,3}.

The exponent spacings are the three U_i−U_j and the three
2U_i−U_j−U_k. The sign can be flipped by interchanging two coordinate
labels. Exchanging the three unordered pairs changes the ordinary
alternant sign and permutes the symmetric factors; after conditioning
on all six spacings nonzero this still gives mean zero. The forbidden
probability is at most 6/D by conditioning on all but one triangular
offset; its largest atom is 1/D, and each linear equation has at most
one value for the unknown. The expansion has 12 signed monomials.
Its exponents lie in [−9(D−1),9(D−1)]; a deterministic rightward
translation of the whole polynomial makes every shift nonnegative
without affecting squared modulus or sign symmetry. Each spacing has
absolute magnitude at most 4(D−1). These properties give a degree-six
kernel for the hierarchical construction. If M≥18D this support is
a valid ordinary trimmed-cell support even when all labels vary.

Put z=exp(2 pi i xi) and a,b,c,d,e,h equal |phi_D(j xi)|² for
j=1,2,3,4,5,6. They belong to [0,1] and are exactly the triangular
characteristic function. Direct expansion, implemented independently by
integer polynomial multiplication in g2_bound7.py, gives

    E|Q|²/12 = 1+2abc+2ade+bdh−a²b−d²−c²h−a²−b²d−e².             (G)

A short all-frequency estimate is E|Q|² ≤ 195/16 if D≥512. Set
A=1−a²−d²−e²+2ade and C=b(a−c)²+(h−b)(c²−bd). Formula (G) is
A−C. Since 2ade≤d²+e² and 2ade≤a²+e², one has both A≤1−a²
and A≤1−d².

* If h≥b, then C≥−b(h−b)d≥−d/4. Thus A−C≤1−d²+d/4≤1+1/64.
* If h≤b then C=ba²−2abc+hc²+(b−h)bd≥ba²−2abc. If a≤1/128,
  this gives A−C≤1+2a≤1+1/64. Otherwise put x=pi xi. From
  a=[sin(Dx)/(D sin x)]²>1/128 follows sin² x<128/D². Using the
  triple-angle formula and |3−4sin²(Dx)|≤3 gives
  c/a≤[3/(3−512/D²)]²<1+1/128 when D≥512, by integer squaring.
  The denominator sin(Dx) is nonzero here whenever sin x is nonzero;
  integer frequencies follow by continuity or Q=0. Therefore
  C≥−(1+1/64)ba²≥−(1+1/64)a², and A−C≤1+1/64.

Multiplication by 12 gives the bound. After conditioning, the moment
constant is at most (195/16)/(1−6/D). Use the *unconditioned* formula
only for computing this conditional upper bound: vanishing on the
rejected offsets is exact.

## Independent rational numerical certificate

The separate program proves the slightly looser bound 207/16 for all
D≥4096. It has no transcendental inputs and needs only Python integers.

If D||xi||≥4, use |sin(pi xi)|≥2||xi|| to get a≤1/64. In (G), drop
all negative terms except −b²d−d², and use bdh−b²d≤d/4. Thus the
normalized excess over 1 is at most 4a+1/64≤5/64.

Otherwise put x=pi D||xi||≤4pi<13 and s(t)=sin(t)/t including
s(0)=1. Each squared characteristic is s(jx)²/s(jx/D)².
The denominator changes s(jx)² by at most

    (1−78²/(6·4096²))^(−2)−1,

since jx≤78, |s(y)|≤1 and s(y)≥1−y²/6 for |y|≤78/4096.
Also |(s(t)²)'|≤1 by s(t)=integral_0^1 cos(tu)du and
|s'(t)|≤1/2. Thus sampling x at mesh 1/U, U=4096, incurs error at
most j/U in each characteristic.

For a rational proof of each grid value, start at (1,0), repeatedly
rotate by angle 2 atan(1/(2U)) with the rational cosine and sine
(4U²−1)/(4U²+1), 4U/(4U²+1), flooring both coordinates to multiples
of 1/S, S=2^42. Each ideal rotation has norm 1, hence coordinate error
after j applications is ≤2j/S. The difference between 1/U and this
angle is at most 1/(12U³) by integrating 1−1/(1+u²)≤u². Dividing
the sine error by j/U therefore incurs at most 2U/S+1/(12U²).
Project the amplitude to [−1,1], square (Lipschitz constant 2 on this
interval), then round down to a multiple of 2^(−23). All ordinates,
including the exact value at zero, are now enclosed.

For a monomial product of factors in [0,1], the error is at most the
sum of individual errors, by telescoping. The sum of coefficient
magnitudes times monomial degrees in (G) is 30, and the weighted sum
of the argument indices is 88. Thus the maximum normalized grid
excess plus 30 times the ordinate/error bound and 88/U bounds the
continuous near-frequency excess. The program finds an upper bound
<0.025116 by integer comparison. The far-frequency bound 5/64 is
larger. Both are below 1/12. This check tests every frequency and
every D≥4096, including resonances, independently of the two-case
algebraic proof.
