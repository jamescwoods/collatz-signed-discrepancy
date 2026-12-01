# A scale-free effective homogeneous bound

For every pair of integers M≥2 and M<K<2M, we obtain

    |K ln 2−M ln 3|>M^(−10).

This is a derived homogeneous inequality, separate from the published Rhin bound for a form with three integer coefficients. Its proof uses the simultaneous-integral argument in pade7.md and the continued-fraction certificates already used independently for the span theorem.

First, for M≥2^131072 the tail argument has |Q|<12 [c^10·4^6·5^7·6^4/2^7]^n with c=2727/1000 and n<log_25(6M)+2. Rational integer powers certify that the bracket is smaller than 25^(199/20). Thus |Λ|>2^(−124) M^(−199/20) since 24·6^10·25^20<2^124. In this range M^(1/20)>2^124, as 131072>20·124.

Second, in a finite slab 2^j≤M<2^u from cf7.py, the certified reduced p/q has q>2^u and 2·2^u |q log_2 3−p|<1. As M<q, qK−Mp is a nonzero integer. By the triangle inequality, |K−M log_2 3|>1/(2q), and hence |Λ|>1/(4q) using ln 2>1/2. In all 108 slabs the emitted bitlength B of q satisfies B+2≤10j, so 4q<2^(10j)≤M^10. These slabs jointly cover 2^14≤M<2^262144.

Finally, for every 2≤M<2^14 the script tests k=floor(M log_2 3) and its successor via integer bit lengths and checks M^10 |2^k−3^M|>max(2^k,3^M). For positive a,b the integral for log gives |log(a/b)|≥|a−b|/max(a,b). All other k lie still farther from M log_2 3. This covers both signs. Substituting into the positive-cycle height estimate gives X<(4/3) M^11 when span≤2 and K<2M. The independent prime-sum and coefficient checks are in pade7.py, the exact CF generation is in cf7.py, and the remaining comparisons are in pade_uniform7.py.
