# Signed exact Hessian lifecycle: same-fluid material law and a new summable oriented compensation sector
25 Dec 2026. Preserve original full-h K0, exactly half matching Q on new exclusive ownership and all existing 3/4 D3. Prior allocations and their replacement squares not reselected. The master quantity is Hnet=G−Q/2 signed, not crude CP−cO or separately summed positive local defects.

## 1. Complete signed operator
Pair variables x,y, U=u(x),V=u(y), d=U−V, ρ=|x−y|, n=(x−y)/ρ. Common spatial derivative ∇_X=∇_x+∇_y; Δ_X applies common translation, hence ∇_X n=∇_X ρ=0. Let D₂=∂t+U·∇_x+V·∇_y, L=D₂−νΔ_X. Actual NS has LU=−∇p(x), LV=−∇p(y), D₂ρ=n·d=q, D₂n=(d−qn)/ρ. Let G_U=∇u(x), G_V=∇u(y) with derivative columns a_i,b_i. Then LG_U=−G_U²−K_p(x), LG_V=−G_V²−K_p(y), K_p=∇²p and −Δp=tr((∇u)²). Write z_i=(B_i,m_i)=(a_i−b_i,(a_i+b_i)/2), and
s_i=(−(G_U²+K_p(x))e_i+(G_V²+K_p(y))e_i,−[(G_U²+K_p(x))+(G_V²+K_p(y))]e_i/2).
Thus L z_i=s_i with full deformation, rotation, pressure and physical viscosity. Rotation is retained in G² (S²+Ω²+SΩ+ΩS); never equated with dissipation.
Let matrix T(U,V,n) be the symmetric 6x6 operator of actual Hnet from b430faf...; R=Σ_i z_i z_iᵀ, then Hnet=tr(TR). On U,V≠0 and ρ>0 the exact matrix material-diffusive law is
LT=−D_U T[∇p(x)]−D_V T[∇p(y)]+D_nT[(d−qn)/ρ]−ν Σ_j D²_(U,V)T[(a_j,b_j),(a_j,b_j)].
Here differentiating K_n, S inverse, D²h, every mixed coefficient is included by the actual derivatives of the explicit T, not replaced by a pressure model. E.g. D_n K_n[ξ]=3(n⊗ξ+ξ⊗n), derivative of S⁻¹ is −S⁻¹(DS)S⁻¹. Matrix entries may be differentiated as rational functions of speed/directions at nonzero endpoints. No external force.

LR=Σ_i(s_i z_iᵀ+z_i s_iᵀ−2νΣ_j (∂_j z_i)(∂_j z_i)ᵀ).
Consequently
L Hnet=Σ_i[z_iᵀ(LT)z_i+2z_iᵀT s_i−2νΣ_j (∂_j z_i)ᵀT(∂_j z_i)−4νΣ_j z_iᵀ(∂_j T)(∂_j z_i)].
Neither of the last terms has a prescribed sign for indefinite T. This is a material law, not monotonicity of the defect.

## 2. Spectral sectors without divisions by eigenvalue gaps
Use T=T_+−T_− with T_± positive semidefinite by spectral calculus, P_H=tr(T_+R), N_H=tr(T_−R). Exactly G=Q/2+P_H−N_H. At repeated or crossing eigenvalues one should not differentiate an individual eigenvector. A smooth regularization f_±(λ)=(sqrt(λ²+ε²)±λ)/2 gives f_+(T)−f_−(T)=T exactly. With spectral projections, derivatives of f use divided differences interpreted by integrals at coincident eigenvalues; hence no division by eigengaps. For Λ=f(T),
LΛ=Df(T)[LT]−νΣ_j D²f(T)[∂_jT,∂_jT],
L tr(ΛR)=tr((LΛ)R)+tr(Λ LR)−2νΣ_j tr((∂_jΛ)(∂_jR)).
Subtract the two smooth equations BEFORE estimating or passing ε→0: D²f_+−D²f_−=0 and Df_+−Df_− is identity. All curvature of spectral splitting cancels in the signed sum, including potentially singular crossing terms. Nonnegative matrix functional does not imply its second derivative is PSD. At zero speed the original H expression is interpreted a.e.; use smooth h_κ(v)=sqrt(|v|²+κ²)v for regularized derivative diagnostics. Do not claim uniform individual higher derivatives as κ→0. The signed algebraic estimate in §4 is gap- and regularization-independent on the original a.e. integrand, not reliant on controlling those higher derivatives.

## 3. Weighted material balance, moving masks
At each pair use W_j=χ_j(ρ)ρ^−3 θ_j where θ_j is the untouched original ownership (all previous disjoint selections excluded). On smooth approximating weights, volume preservation of both endpoints gives
d/dt ∫∫W_j Hnet=∫∫W_j L Hnet+∫∫(D₂W_j+νΔ_X W_j)Hnet.
D₂χ_j(ρ)ρ^−3 includes q∂_ρ and any explicit boundary time derivative; Δ_X radial factor zero. Actual evolving θ_j contributes D₂θ_j and Δ_Xθ_j, including interfaces in an appropriate weak limit if it exists. No silent deletion of boundary terms nor differentiation of sharp masks without justification. Source partitions as in §4 are algebraic at fixed t, so NO derivative of moving selection masks is needed to bound their actual source integral. A time-telescope obtained from this balance would require control of full endpoint stock and commutators; that control is not claimed.

## 4. New disjoint sector preserving the true positive response
Let Z=||∇u||₂², A=||Δu||₂², M running max Z, a=A/M², Rν=(Z+a)/(ZA)^(3/4), on r_j>Rν. Choose fixed δ>0, τ_j=(Rν/r_j)^δ(1+a/Z). On remaining original ownership select either:
(a) operator condition ||T_−||op≤τ_j/2; then N_H≤τ_j/2 tr R≤τ_j(|G_U|²+|G_V|²), so all P_H retained;
(b) true signed orientation condition N_H≤(1/2)P_H+τ_j(|G_U|²+|G_V|²). This includes (a) and can select geometries with large negative eigenvalues if the real gradient projections permit. It leaves Q/2 plus at least half the actual P_H. Equivalently a sufficient spectral-projector criterion uses ||T_-|| tr(P_- R) ≤ (1/2)lambda_+ tr(P_+R)+τ_j(|G_U|²+|G_V|²), with lambda_+ the least strictly positive eigenvalue, zero if none. No reciprocal eigenvalues. All selection conditions hold instantaneously or not; no trajectory persistence assumed.
Proof: tr R=Σ_i(|B_i|²+|m_i|²)≤2(|G_U|²+|G_V|²), and direct signed identity G=Q/2+P_H−N_H. On (b) G≥Q/2+P_H/2−τ_j (|G_U|²+|G_V|²). Integrating for each fixed y−x the gradient density is 2Z; annular kernel bounded mass. Total newly charged RHS is ≤C Σ_{r_j>Rν} τ_j Z≤Cδ(Z+a). The dyadic geometric constant is uniform in shell count/moving Rν/number of reactivations. Integrate along the same smooth history, using already finite clocks ∫Z and ∫a. No D₃ charge, no repeated Q or previous new-star squares. Retain the available P_H/2 only on this new exclusive selection; it must not be used again in another allocation. The independent all-gradient SPD family is automatically favorable but already closed; exclude that share too.

One may similarly test the integrated inequality on a whole shell or group of shells with precisely the same untouched owner, using actual signed P_H,N_H integrals and the corresponding summed τ_j grad² budget. This is a sufficient criterion for a signed net bound, not a proof that all shells satisfy it. Positive contributions used in that signed cancellation cannot also be retained as a separate favorable debit or spent elsewhere.

## 5. Remaining obstruction
CORE 5c6fddc... exhibits genuine negative and initially growing Hnet at admissible periodic solenoidal fields, but membership in the original R³ leftover ownership has not been certified (old cutoffs and domain/normalizations matter). The stronger new structural positive family 68e01b.../e3179a... is valid and excluded from new costs. Numerical full-shell tests may measure the true N_H/P_H and unspent positive response, not prove their uniform integrated dominance. Outside the new selectors, no bound of the full signed integral over the remaining pressure/mixed sectors follows from these exact identities. R_rem open.