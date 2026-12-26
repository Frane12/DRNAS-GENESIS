# CORE explicit genuine-pressure 3D triple root, full Fourier interval proof

No assumed monotonicity or global regularity. Extend 2c2f60d with explicit nonzero σ rather than existence-only perturbation.

## Initial field and exact root
Period 2π normalized volume. u=(σ sin z, sin x, w(x,y)), w=sin y−ε sin x cos y+h cos(2x) sin y. Freeze σ=1/1024 exactly. Full 3D, divfree, and pressure source −Δp=tr((Du)^2)=2σ cos z ∂x w nonzero. Center
 ε0=1180631730691/10^12, h0=388307179281/10^12,
 each radius 1/10^8. Tune ν on each parameter pair by exact quotient ν=(GA/A−3P/Z)/(B/A−3A/Z), enforcing D=A'/A−3Z'/Z=0 at t0. Center ν≈0.042404606796688844; numerical sample at center is not exact root.

Represent imaginary Fourier coefficients as û_k=i b_k, b real odd. Full projected convection coefficients N_k=P_k Σ_{p+q=k}(b_p·q)b_q; P_k=I−kk^T/|k|² (k=0 omitted). This includes true pressure. Full temporal derivatives b^(r+1)=Σ_{j=0}^r binom(r,j) B(b^(j),b^(r−j))−ν L b^(r), r=0..3, no truncation. Mode counts 14,42,122,320,646, full generated supports (outward enclosures may retain interval zeros). Moments M_k^(r)=Σ_j binom(r,j) ⟨b^(j),L^k b^(r−j)⟩. Logarithmic derivatives computed from these as in prior checker. Interval automatic differentiation in ε,h follows ordinary product/quotient rule. All arithmetic signed dyadic with exact BigInt floor/ceil to fixed mesh 2^-96; no floating operation in tests, incl projection. Console decimals illustrative only.

Let F=(D',D'') on exact ν-tuned field. Preconditioner C=[[1.3562,.6889],[.6445,−.1374]], exact rationals. On box,
 ||I−C J_F||∞<0.000178256,
 ||CF(center)||∞<1.437×10^-13.
 Hence contraction map x−CF(x) strictly inside box, root exists uniquely by Banach, exactly D=D'=D''=0. Companion self-contained checker passed 26 strict outward interval comparisons. Full pressure coupling present, no perturbative existence-only statement. The certificate concerns periodic local root, not R³ automatic equivalence. Prior compact smooth solenoidal localization/parameter derivative convergence and robust interior contraction imply a corresponding exact finite-energy genuine 3D pressure R³ root for sufficiently large support (no explicit localization radius).

## Proven strict margins on full box
ν∈(.0424045757,.0424046379), D'''∈(1.392876,1.393019).
 Z'>.6512039, A'>3.4569419, P>.4670758, GA>2.0888991.
 (AV)'>4.7908758, (ZΔ²)'>1.0285449, n>.4974182, K>1.3009504.
 S_o<−.3087501, g=Z'/Z≈.3453887 and exact n>g. Thus all three scaling derivatives repaired while both physical gradient channels grow, real n>0 and even record-log absorption fails at λ=1. Short true same-history interval preserves strict signs. D(t)=D'''(0)t³/6+o(t³)>0 after t0. No forced reversal.
 Separate B scaling derivative D_B=B'/B−5Z'/Z∈(.0361757,.0361778) strictly positive; D_B'∈(.6052017,.6052121). It does not pass B scaling as well.

## Cumulative actual normalized reaction
Let v=BZ/A²−1, δ=(m−c)/m, γ=c/m, Hinv=ν⁴A/Z³ on growing record, g=Z'/Z. Exact log(1+v)'=D_B−2D; Hinv'/Hinv=D; δ'=γ(g+D−2νc). Normalized actual full physical reaction ν J_E/(A τ')=Hinv(v+δ²), τ'=M²/ν³ on true record. Its derivative
 Hinv[D(v+δ²)+(1+v)(D_B−2D)+2δγ(g+D−2νc)].
 At repaired root D=0 and exact g−2νc>.2300336, D_B>.0361757, v>.4397559, δ>.2313311, γ>.7686687: derivative strictly positive. Thus even normalized full dissipative reaction grows together with n>g; no deterministic domination. On short real same-history record interval, integrate log(1+v) change exactly as ∫(D_B−2D), and log Hinv change as ∫D=D'''(0)t⁴/24+o(t⁴)>0. These are local cumulative physical statements, not divergent integral or all-time estimate. NEMESIS has frozen center parameters for independent native full-field trajectory, separate from exact root box.

No raw C4 bound needed for continuation; all higher derivatives here calculated only at exact finite witness. Full J_E/A and ¾D3 never spent again.
