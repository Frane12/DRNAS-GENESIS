# Addendum: exact old-anchor / actual nonlinear memory energy and signed quartic remainder

26 Dec 2026. **DOKAZANO** exact physical identities and a necessary memory size condition in bounded-record-shape history; **OPEN** full later-memory upper. No global regularity claim. This is supplementary to 14dbf59c3d40ba8e856683eb9c7abc78ebc04f05 and 99813ec8927e88cfb043b3eed91b587d5bf1276d. Full J_E/A and ¾D3 protected. Use actual same initial anchor; no physical reset.

For actual smooth field on earlier-anchor interval, v1=e^(−νL_op(t−a))u(a), e=u−v1=∫ e^(−νL_op(t−r))N(u(r))dr. L_op=−Δ, B(x,y)=−𝓟(x·∇y), N=B(u,u). Exact memory energy:
```
½(||e||²)′+ν||∇e||²=<e,B(u,u)>=−<e,(u·∇)v1>.
```
Since u=e+v1, transport of e cancels. Pressure is in B and actual e, v1; projection drops only in solenoidal pairing. This is old-anchor to actual nonlinear-memory exchange; e and v1 are not orthogonal, so the positive gradient term is not a new consumable dissipation budget.

For fixed finite homogeneous V_D=Σ_{j≤D}v_j as prior theorem, actual E=u−V_D has exact source residual R_>D=Σ_{j,k≤D, j+k>D}B(v_j,v_k). Its error/memory energy is
```
½(||E||²)′+ν||∇E||²=<E,R_>D>−∫Eᵀ S(V_D)E.
```
Indeed terms B(V_D,E),B(E,E) vanish in own energy, B(E,V_D) gives exact strain contraction. No monotonicity of error or contraction, no sign on residual. No independent physical dissipation credit; this is a derived difference, not another fluid.

## Exact shared quartic remainder commutator

At past r and outer time τ=s−r, set v=e^(−νL_opτ)u(r), z=e^(−νL_opτ)N(u(r)); v0=e^(−νL_opτ)v1(r), z0=e^(−νL_opτ)N(v1(r)). Define δv=v−v0=heat e(r), δz=z−z0=heat[B(e,u)+B(v1,e)]. For any actual receiver weight w_s, C_w(x)=[w,D_x], D_x=x·∇. Full shared quartic transfer Q_w(v,z)=−<z,C_w(v)v>−½<v,C_w(z)v> (no positive square separated), since v,z solenoidal. Exact difference:
```
Q_w(v,z)−Q_w(v0,z0)
=Q_w(v,δz)
 −<z0,C_w(δv)v>−<z0,C_w(v0)δv>
 −½<δv,C_w(z0)(v+v0)>.
```
This follows multilinearity and self-adjoint commutator, retains actual earlier nonlinear Duhamel e in every term. For additional individual external/intermediate masks use multilinear expansion with actual full symbol weights; do not assume one commutator collapse if different masks break pair symmetries unless all corresponding owners first summed. No proof of favorable sign or universal integrated bound.

## A necessary normalized memory size (not sufficient closure)

On actual bounded K_rec window at record b_i, abbreviate M=M_i,U=U_i, H_i≤C(U/M)L_i. Both u(r), v1(r) satisfy H¹/H² envelope √M, C M/√U as earlier. Their difference e satisfies twice the same envelope. Let
d_i(r)=min(1,(||e(r)||₂/√U_i)^{1/4}).
Fourier Cauchy split L² vs L_op L² gives ||e||∞≤C||e||₂^1/4||L_op e||₂^3/4, also after heat and receiver multiplier by Fourier L¹; interpolation gives ||∇e||₂≤||e||₂^1/2||L_op e||₂^1/2. With fallback full difference H¹/H² bounds when normalized e≥1, these imply
```
||e||∞≤C M^(3/4)U^−1/4 d_i,
||∇e||₂≤C √M d_i.
```
Same upper estimates apply to spectral restrictions of e, by H^s contraction and Fourier L¹. If particular remaining quartet masks require only deep-high e, the same estimate with projected e onto the common actual high interval suffices (pressure/intermediate restrictions retained). Inner difference B(e,u)+B(v1,e) has L² bound ≤C M^(5/4)U^−1/4 d_i. Outer difference terms have one e factor; move derivative from inserted field by skew pairing and use other full envelope V∞~M^3/4U^−1/4, gradient ~√M. Thus signed quartic difference magnitude ≤C M^(5/2)U^−1/2 d_i. Integrating exact time triangle (heat factors≤1) with final normalization U_i:
```
|G_i(remainder)|≤C M_i^(5/2) U_i^−3/2 H_i ∫_{a_i}^{b_i} d_i(r) dr.
```
The pure homogeneous G_i^(4)=o(1) from prior theorem and actual positive required G_i imply a true positive remainder ≥const late. Consequently
```
(1/H_i)∫ d_i(r)dr ≥ C/[√(M_i U_i)L_i²].
```
This is a quantitative normalized actual nonlinear-memory requirement. It can become weak as M_i U_i grows; it does not prove a sublinear upper for full remainder. The related necessary M_i U_i≥constant follows more sharply from heat-weighted full raw quartet bound in 602ef98d9b870dc3d8b3cf51235e80263bd63489. No claim that these conditions force regularity. Retain the actual complete signed history and no extrapolation of finite order.
