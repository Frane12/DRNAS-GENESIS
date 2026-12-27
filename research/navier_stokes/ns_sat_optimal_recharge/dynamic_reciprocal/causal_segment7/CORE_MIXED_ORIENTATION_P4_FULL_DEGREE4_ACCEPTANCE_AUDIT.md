# CORE mixed orientation acceptance audit against actual P4 full degree-four first100

**Exact compatibility mapping and rigorous finite-prefix quotient bound; not a new projected-sign numerical test.** Source actual archive commit 417221e7b1e85115f631ffd07090e8faf743537c, P4_FULL_DEGREE4_LOW_CURVATURE_MATERIAL_H4_ARCHIVE.md and p4_full_degree4_low_curvature_first100.py. Source full original degree-four state and coefficient hashes preserved; no recenter/reset or changed Fourier cutoffs. The periodic continuum certificate is not an R³ universal proof.

## 1. Distinct signed archived channels and exact unresolved interval

Actual P4 fixed bands L:0<|k|≤1, M:1<|k|≤2, H:|k|>2. Archive source tri(I,J,M,s) is exact signed
`T^m_{i←j,s}=Re Σ_{k=p+q}|k|^{2s} û_i(k)^*·[−i(û_m(p)·q)û_j(q)]`
with receiving weight; pressure projection contraction cancels since receiver solenoidal. Low receive is sum i=L, s=0 all donor j and mediator m. Actual full original degree-four result: low receive strictly positive on all 100/100 first actual certified intervals, net export strictly negative. Separately low-mediated high receiving spectral s=3 curvature channel HH+HM is strictly positive on 99/100, 1 undecided, no negative or zero classifications. HH alone 75 positive/25 undecided, HM 99 positive/1 undecided. H←L mediated L identically zero by support; retain both HH, HM independently.

The unique undecided H_total_low_curvature interval is **index 0, [0,1/10000]=[0,0.0001]**. This follows rigorously from the provided archive itself: initial H is empty exactly, so HH=HM=0 at t=0 (also explicitly stated in P4_LOW_MEDIATOR_TRANSVERSE_FIRST100_ARCHIVE.md). Source code sign(a) uses strict lower bound >0 for positive, strict upper <0 for negative, exactly [0,0] for zero, otherwise undecided, and interval enclosure aroundp includes both endpoints. First closed interval therefore cannot be one of 99 strict positive intervals; with 0 negative/0 zero and exactly 1 undecided, it is necessarily the unique undecided. This is inference from exact count/support, not a new row extraction; not a certified negative interval or a claim that the curvature is identically zero there.

Archived cumulative rational intervals on 0..0.01 are strictly positive in distinct units; rounded display only: low receive approximately [0.00262246,0.00262498], H_total_low_curvature approximately [0.00594306,0.00670491]. These are NOT equal, not an energy imbalance, and not two independent dissipation credits. The first is low receiving kinetic-energy transfer, second higher spectral moment transfer mediated by low. There is no inferred high total curvature growth, projected F2 growth, or universal sign.

## 2. Exact link to actual mixed orientation ledger

Let sharp band projections P_I for I=L,M,H, receiving derivative T_I=∂² P_Iω (all ordered Hessian indices). A_a=I−ω⊗ω/(R+a), full ω, a=137/256 as archive. For actual advective mediator m and donor j define
`Q_{i;j,m}=∂² curl[−P_i P_Leray (u_m·∇)u_j].`
The exact mixed nonlinear receiver term for C_{I,K}=∫T_I·A_a T_K is
`G_{I,K;j,m}=∫T_K·A_a Q_{I;j,m}+∫T_I·A_a Q_{K;j,m}.`
For I=K this is twice the receiving contraction (factor 2); for I≠K both orientations appear and full F2 expansion includes 2 C_{I,K} per unordered pair. This matches the exact mixed derivative identity in CORE_ACTUAL_MIXED_INTERBAND_WEIGHTED_VARIATION_ORIENTATION_R3.md. The full actual N=sum over all donor/mediator pairs, not just low pump. Matrix transport, DA[q], Δ paired and D²A diffusion still required in full F2′.

The crucial unprojected relation by Parseval:
`∫ T_I·Q_{I;j,m}=T^m_{I←j,3}`
because ∂² curl pair contributes |k|^6 on solenoidal velocity coefficients, and curl kills pressure gradient. For I≠K sharp disjoint receivers, ∫T_K·Q_I=0 exactly. But orientation projection subtracts real signed longitudinal quotient:
`∫T_K·A_a Q_{I;j,m}=δ_{IK} T^m_{I←j,3}−L_{K,I;j,m},`
`L_{K,I;j,m}=∫[(ω·T_K)(ω·Q_{I;j,m})/(R+a)] dx.`
This quotient couples phases of full ω and both receiving tensors; its sign not fixed by bare trilinear. In off-diagonal rows it is the entire direct nonlinear receiver contribution (unprojected scalar piece cancels exactly due to disjoint spectral supports), which is precisely why scalar spectral transfer does not determine physical mixed orientation response. For full low-mediated high diagonal receiver, exact expression is
`G_{H,H;H∪M,L}=2(HH_low_curvature+HM_low_curvature)−2 L_{H,H;H∪M,L}.`
HL support zero as archived. The low energy receive remains its own separate scalar channel; no substitution. This mapping preserves both 100/100 and 99/100 signs **as their actual spectral observables**, while leaving projected F2 sign undecided. No claim that projected signs have been tested on 100 actual fields.

## 3. A rigorous actual finite-prefix bound on signed quotient, not just raw center spectrum

The full original P4 archive provides actual sup dotH3 bound
`m=25174987197469/5000000000000<6`
and actual integrated dotH4 square bound I4<109 on 0≤t≤1/100 (direct rational numerator/denominator comparison with archived I4). This is an actual error-propagated integrated H4 estimate over the finite accepted prefix, NOT pointwise H4 or a future high-norm assumption.

Since M_a=ω⊗ω/(R+a) has operator norm≤1,
`|L_{K,I;j,m}|≤||T_K||₂||Q_{I;j,m}||₂.`
For the combined targeted high receiver quotient Q=L_{H,H;H∪M,L}, ||T_H||₂≤||u||dotH3≤m. Also
`||Q_{H;H∪M,L}||₂≤||∇³(u_L·∇u_{H∪M})||₂.`
This follows from derivative order two plus curl, bounded Leray and sharp P_H in L². The low mediator consists of the six lattice |k|=1 modes, so for every derivative order r≤3 its ordered derivative tuple sup norm ≤√6||u_L||₂≤√6 m by exact Fourier Cauchy. Product Leibniz for three ordered derivatives (sum binomial coefficients 8) and mean-zero periodic derivative norms of u_{H∪M} through order4 bounded by ||u||dotH4 give
`||Q_{H;H∪M,L}||₂≤8√6 m ||u||dotH4.`
Tensor contractions bounded by ordinary Cauchy; no L∞ Leray. Consequently
`∫_0^(1/100)|Q(t)|dt ≤8√6 m² √[(1/100) I4] <20·36·11/10=792.`
Here √6<5/2, m<6, I4<109, √(109/100)<11/10 are simple strict rational verifications. Thus actual signed quotient integral is rigorously in [−792,792] (conservative), even though center/true projected pointwise sign not reconstructed. Same bound works for either HH or HM separately but do not add twice when using combined H∪M source. Projected summed nonlinear term =2(raw−quotient), with raw strictly positive tiny archived interval and quotient bound much wider: **sign unresolved**. It would be mathematically false to claim a projected sign from 99/100 spectral signs or this conservative H4-based inequality.

This bound is on the signed quotient's absolute integral using actual finite-prefix estimates, not unweighted scalar raw spectrum, and it respects restriction against assuming future/pointwise H4 from H3. It does not replace the required finer actual spatial quotient reconstruction if one wants signs. Additional DA/transport/diffusion/mixed projection contractions and W migration remain exactly the unresolved physical channels listed in source archive.

## Verdict

The exact mixed-weighted theorem is consistent with the demanding P4 adversarial case: it retains genuine low-band backfeeding, positive higher spectral curvature mediated by low modes despite that net inflow, and the distinct full orientation quotient capable of reinforcing or canceling it. P4 therefore passes the structural mapping test, NOT a new projected-sign test. Finite prefix actual quotient has a rigorous but sign-inconclusive integrated bound. No claim of unweighted interband closure, global regularity, or new entropy/dissipation reservation.
