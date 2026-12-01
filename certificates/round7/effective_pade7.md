# Optional stronger all-period bounds from the finite Padé height input

These corollaries use pade7.md for their height cap. They are logically independent of the six-term Rhin-only proof of 5/4.

1. With X<2^130 M^12.5, stop the signed determinant hierarchy at r=11. Keep the effective7.md height slabs below r=11, and for its final upper height use p=12.5 and c=130. The exact minimum margin at j0 is greater than 921 bits, for beta=267/1000.
2. With the stronger X<2^125 M^11 on M≥2^131072, take j0=262144, already in that range. Keep the order-six G2 and other kernels from quarter7.md. At levels 1 through 8 take the usual upper height C_(r+1) M^(r+2); at level 9 take p=11 and c=125. Every level uses full peeling and all remaining heights have been covered. No partial-rank argument is used. With beta=7/25 the nine strict entropy margins are positive as shown in effective_pade7.out, using exact rational and integer comparisons. The CF bridge is valid for beta=1/3 on the entire range below 2^262144, so a nontrivial primitive integer cycle of coprime parameters must have Span>32/25 at every period.

The quoted Padé cap is separately checked, as are the classical Chebyshev bounds entering its LCM cost. If only the published Rhin bound is imported as the all-period analytic input, quarter7.md remains the relevant conclusion.
