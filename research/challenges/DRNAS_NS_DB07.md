# NS-DB07 — radial shell error comparison and infinite tail

Scope: unforced mean-zero smooth incompressible flow on the 2π-periodic 3-torus, viscosity scaled to one, cyclic rational initial data. Reuse DB06.1's rational piecewise quadratic reference v, exact full-space Bernstein residual R=v_t+Av-B(v,v), and DB02's analytic continuation criterion X_-1(u)<2. The candidate itself is not a certificate. No new entry is asserted before verification.

## Shell norms and low-shell equations
For w=u-v, define y_i=Σ_{(i-1)<|k|≤i}|w_k|, i=1,...,L, and y_T=Σ_{|k|>L}|w_k|. These are X_0 error norms, not X_-1. The zero mode is zero. For k=p+q≠0 the symmetrized Leray bound used in DB02 yields |[B(v,w)+B(w,v)]_k|≤|k|Σ|v_p||w_q| and |B(w,w)_k|≤|k|/2 Σ|w_p||w_q|. All sums include all actual error modes.

Let a_p be a rational upper bound for sup |v_p| on a time slab, from the maximum norm of its three Bernstein controls; a_p=a_-p. Let C_ij=max over source q in shell j of Σ_{p:p+q in shell i} a_p. For finite target i the maximum for tail sources need only inspect |q|∞≤K+L, since v is supported in [-K,K]^3. Exact nonnegative integer convolution of a_p (scaled by 10^12) with the target indicator computes these sums: symmetry a_p=a_-p identifies convolution at q with the desired sum. Polynomial packing uses base 2^64, strides 1,M,M², M=2(K+L)+1, and verifies Σ scaled a_p<2^64; no carry or spatial aliasing. Direct convolution control is independent.

For each low shell i, min |k|²≥(i-1)^2+1=λ_i. Then
D⁺ y_i≤-λ_i y_i+i[Σ_j C_ij y_j+(1/2)Σ_{(j,l) compatible with i}y_j y_l]+R_i.
The compatibility test only excludes impossible triples by triangle and reverse-triangle inequalities. R_i is the maximum across the five Bernstein controls of the unweighted residual norm in shell i, calculated with exact integer pressure projection and upward square roots. The reference residual includes the full expanded Fourier box, not merely retained modes.

## Infinite tail
Write V=Σ a_p, W=Σ|p|² a_p, A=V+Σ_j U_j and B=W+Σ_{i≤L}i²U_i, with U_j trial upper caps. For q in the high tail, |q|=r>L, symmetry and concavity give Σ_p |p+q| a_p ≤ V r + W/(2r): pair p,-p and use (|q+p|+|q-p|)/2≤sqrt(r²+|p|²)≤r+|p|²/(2r). The same estimate holds for the low-error coefficients by reality, with V_low≤Σ U_i and W_low≤Σ i²U_i. High-high self-interaction is bounded by y_T Σ_{|q|>L}|q||w_q| using |p+q|≤|p|+|q| and the factor 1/2. Thus all terms sourced from high error modes, together with viscous damping, are bounded by q_T y_T, where
q_T= max_{r≥L}(-r²+A r)+B/(2L)
= (-L²+AL if A≤2L, else A²/4)+B/(2L).
The low-to-tail reference coefficient is bounded by T_i=Σ_{|p|>L-i}(i+ceil|p|)a_p. The low-low tail contribution is at most (1/2)Σ_{i+j>L}(i+j)U_i U_j (ordered pairs). Therefore
D⁺y_T≤q_T y_T + Σ_{i≤L}T_i U_i + (1/2)Σ_{i+j>L}(i+j)U_i U_j + R_T.
No truncation of the actual error tail is assumed.

## Continuous comparison and continuation
On each slab, freeze trial caps U and obtain constant rates q_i and sources f_i as above. With incoming upper Y_i and h q_i<1, choose outgoing E_i by rounding upwards the maximum of (Y_i+h f_i)/(1-h q_i) and Y_i+h(q_iY_i+f_i). Check E_i≥0, max(Y_i,E_i)<U_i, and (E_i-Y_i)/h≥max(q_iY_i,q_iE_i)+f_i for every band. Linear supersolutions hold throughout the slab by a first-exit bootstrap, not just at samples. Caps are found by iterative enlargement; failure prompts time subdivision or an inconclusive report. Incoming errors are never reset.

The bounded X_0 error and finite reference give bounded ||u||∞ on each accepted slab. The standard H1 estimate, obtained by pairing with Au and applying |<Au,B(u,u)>|≤||u||∞||∇u||₂||Au||₂ and Young, gives continuation across any finite collection of slabs, including the first-exit argument before a putative maximal time. At each accepted endpoint X_-1(w)≤Σ_i E_i / sqrt_lower(λ_i)+E_T/L, with exact positive downward-rounded square roots. If X_-1(v)+this error is strictly below 2, DB02 yields global smooth continuation for that specified datum.

The workflow compares coarse and fine shell runs at a/ν=2 and explores 2.25, 2.5 and 3. Successful execution alone is not STRICT_ENTRY. Large high-shell residual or overly broad caps may still make the method inconclusive; this is not evidence of singularity. Independent mathematical and implementation review is required. No family-wide bound, universal regularity, novelty claim, or registered NHC certificate is asserted. 
