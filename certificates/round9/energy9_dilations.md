# A dilation distribution that attains the spectral floor

Let P(x)=sum_j c_j x^j be a nonzero finite real zero-sum stencil. After monomial translation take the support in [0,H]. Write C=sum c_j². For every epsilon>0 there is a finite distribution of nonzero positive integer dilations d such that, uniformly for complex |z|=1,
   
   E |P(z^d)|² < C + epsilon.

The mean of the same quantity on the unit circle is exactly C by orthogonality for each d, so this gives its optimal uniform ceiling as an infimum. Dilations preserve order of vanishing, signed weights and number of summands. An independent global sign enforces zero-mean signed marks.

**Proof.** Expand |P(z)|²=C+sum_{h=1}^H a_h Re(z^h) where a_h=2sum_i c_i c_{i+h}. Because P(1)=0, writing A=sum(a_h)_+ and B=sum(-a_h)_+ gives B=A+C. Start with two independent uniforms U,V on {1,...,N}, and write F(j)=E Re(z^{j(U-V)})=|N^{-1}sum z^{ju}|² in [0,1]. For A=0 the desired unconditioned bound is C. Otherwise draw H+ and H- with probability respectively (a_h)_+/A and (-a_h)_+/B. For t=0,...,S-1 let D_t be the product of t independent copies of H+ and S-1-t independent copies of H-. Mix indices with weights w_t=(A/B)^t/(1+...+(A/B)^{S-1}). The products H+ D_t and H- D_(t+1) have identical laws, with the extra lag independent in each case. Hence the nonconstant part of the averaged spectral cost is precisely

   A w_(S-1) E F(H+ D_(S-1)) - B w_0 E F(H- D_0) ≤ A w_(S-1).

This uses A w_t=B w_(t+1) and holds for every z, regardless of any rational frequency aliases. The event U=V gives P(1)=0; condition it out and take d=D_t |U-V|. The conditional cost is at most (C+A w_(S-1)) N/(N-1). Take S large and N large. Every shift of P(x^d) is ≤H^S(N-1). The conclusion extends to a finite trimmed interval by ordinary zero extension with precisely the same full/retained size factor as in Round 7.

**Which degrees attain Newton's bound.** The product stencils P(x)=prod(1-x^{d_j}) have order m=number of factors. Explicit lists in energy9_dilations.py attain C=2m for m=1,2,3,4,5,6,8. At m=7 an ideal Prouhet–Tarry–Escott solution gives C=14 directly, reaching the same floor. The quoted pair is already known (Theorem 5.4.2 of the Waterloo thesis at https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/15979d95-3eb1-42e3-8101-ef89e4e9bbbe/content). Its order is verified by exact binomial moments. Thus the spectral minimum for every order m=1,...,8 equals 2m as an infimum over finite randomized nondegenerate integer stencils; multiplicative order retention modulo a varying rational denominator is not claimed for the unfactored degree-seven example. The first part of the proof works for every supplied zero-sum stencil regardless of optimality. The script certifies costs within 0.01 of C, and bounds the shift widths by exact integer powers. These optimal spectral costs are structural information; they do not improve the r=3,4 asymptotic convexity obstruction that already used the minimal leading orders.
