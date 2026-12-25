# Full anchored material pressure jerk: exact nonlocal feedback and uniform microscopic receiver subshare
26 Dec 2026. A genuine bound on a compact-near contribution to material pressure JERK paired with actual homogeneous scalar receivers, not a new independent pressure production credit or uniform bound for original R_rem. Full signed actual field, no D3 debit. Initial regularity and record bounds as previously proved d6c72a3... .

## 1. Exact full increment jerk and Galilean invariance
Let G_N(z)=1/(4π|z|), K_{aij}=∂a∂i∂j G_N full distribution, δ_z u=u(x−z)−u(x), a=D_t u=−g+νΔu, g=∇p. Anchored pressure gradient g=∫K δu_i δu_j by full derivative/incompressibility cancellations (use distribution definition and smooth strip).
At fixed z and moving physical endpoint x, D_t^x δu=δa−(δu·∇)u(x−z). Since ∂z δu=−∇u(x−z), the last term of the product derivative is +δu_l ∂z_l(δu_iδu_j). Integrate by parts in z, div_z δu=0. Therefore actual material pressure jerk
 j_{p,a}=−D_t^x g_a
 =−∫K_aij(δa_i δu_j+δu_i δa_j) dz
   +∫(∂z_l K_aij) δu_l δu_iδu_j dz.
For full R³ this is the distributional identity where justified by smooth data and decay; for the compact anchored kernel below all integrals are absolutely convergent at finite smooth times. Kernel singular near0 K~r^-4, ∂K~r^-5, increment product orders r²,r³ respectively, radial integral finite. Contact terms annihilate at diagonal to matching order; inner integration-by-parts surface K δu³ O(r^-1) times area r² vanishes. No absolute translational velocity; constant sweeping cancels exactly, in agreement with Poisson commutator identity 4e00c6... .
Substitute actual δa=−δg+νδΔu:
 j_p = 2∫K δg_i δu_j −2ν∫K δΔu_i δu_j +∫∂_lK δu_l δu_iδu_j,
with exact tensor symmetry i,j. Shows actual prior pressure contributes to its own later jerk through velocity increments, plus genuine viscous and cubic geometric terms. No sign asserted for any full combined contraction.

## 2. Source splitting and moving radius; no derivative of sharp strong mask
Use actual compact anchor Kμ_R=∂aij(G_N−G_N*ψ_R), ψ fixed radial smooth unit mass supported within R. Its complement K*ψ_R is smooth (not necessarily compact); sum equals true pressure kernel. For g_R=∫Kμ_R δu_iδu_j, with R(t) locally AC,
 j_{p,R}=−∫Kμ_R(δa_iδu_j+δu_iδa_j)+∫∂_lKμ_R δu_lδu_iδu_j−R′∫∂_R Kμ_R δu_iδu_j.
The last term is motion of an allocation boundary, not a fluid acceleration; if decomposing full jerk it is canceled by opposite complement derivative exactly. On compact source differences and finite lower cutoff the same formula works, with each kernel-radius derivative retained separately. Do NOT differentiate discontinuous χ_s and pretend its derivative zero. This proof uses full unmasked compact anchor, or differences thereof, not a separate masked jerk field.
For far/complement smooth kernel K_f=K−Kμ_R use actual stress:
 −D_t^x g_f =−∫K_f(a_i u_j+u_i a_j)(x−z) +∫∂_l K_f δu_l u_i u_j(x−z)−∫∂_t K_f u_i u_j(x−z).
The compact gauge terms combine exactly with far expression to recover full j_p. Old bounded far pressure action is NOT automatically bounded far jerk action. No duplicated far allocation.

## 3. New uniform microscopic material jerk pairing
Take original exterior receiving shell r_j=R0 s_j, original homogeneous scalar receiver T_j (including actual receiving restrictions, full scalar increment or retained high constant on its support) and adjoint Ψ_j projected by any original scalar L² contractive input mask:
 Ψ_j=I_j^*[Dh(u)T_j u+T_j h(u)].
Use actual derivative bound from old anchored source exchange:
 ||∇Ψ_j||₂≤C(r_j G1+G0)√Z, G0=||u||∞≤C Q,G1=||∇u||∞≤C Q², ||∇a||∞≤C Q⁴ (full prior material acceleration and pressure Hessian bounds). Same estimate holds for common receiver Ψ_m using actual increment representation. No uniform high gradient assumed.
Choose fixed L_*>0 small and monotone record radius
 R_j=min(R_fixed,j, L_* s_j^δ Q^(-5/2)(1+s_j Q)^(-1/2)), δ>0,
R_fixed,j chosen within old compact anchored near cutoff, fixed smooth radial profiles; R′/R=0 at cap or −[5/2+sQ/(2(1+sQ))]m, m=Q′/Q≥0 a.e. No physical loss assigned to partition.
For the first two jerk terms, exact pair exchange: Kμ_R odd in z, δaδu symmetric under (x,z)→(x−z,−z); ∂z K even and δu³ odd, so BOTH pairings with Ψ_j insert 1/2 δ_z Ψ_j. This is the actual signed receiver exchange before absolute estimates. Bounds ||δu||₂≤r√Z, ||δu||∞≤r G1, ||δa||∞≤r||∇a||∞, ||δΨ||₂≤r||∇Ψ||₂. The radial integrals for K r³ and ∂K r⁴ both cost C R² (third/fourth Newton derivatives and d³z). Consequently
 |paired material jerk (without moving radius)|≤C R_j² (||∇a||∞+G1²) √Z||∇Ψ_j||₂
 ≤C R_j² Q^5(1+s_j Q) Z ≤C s_j^(2δ) Z.
All previously closed pressure-force receiver masks preserved as context. This is new jerk control not a second accounting of their pressure source energy.
For moving radius ∂_R K odd, supported ≤R, |∂_R K|≤CR^-5 (exact scaling from smooth mollifier). Same exchange radial integral r^5 costs C R, so
 |paired moving-radius jerk term|≤C |R_j′| R_j G1√Z||∇Ψ_j||₂
 ≤C s_j^(2δ) Q^-2 Z m ≤C s_j^(2δ) Q^-1 m.
Sum shell geometric factors, integrate original ∫Z≤E0/ν and ∫Q^-1 m dt=1−Q(t)^-1≤1. Uniform absolute cumulative bound for this actual compact near JERK pairing including its changing source split, independently of number of records/scales/reactivations. The matching complement retains the opposite moving derivative; if recombining, cancel instead of paying same term twice. No use of finite D3. This micro jerk radius lies within or below previously closed compact PRESSURE source radius; the NEW result is on its material time derivative, not a new separate force credit.

## 4. General signed jerk telescope and remaining obstruction
For any smooth actual test Ψ(t,x) with paired coefficients included, exact incompressible integration
 ∫_0^t ⟨Ψ,D_t g_R⟩ds=[⟨Ψ,g_R⟩]_0^t−∫_0^t⟨D_t Ψ,g_R⟩ds,
where D_t(Tu)=T a+[u·∇,T]u+T′u, full actual source/receiver motion explicit. In raw common pressure feed q² W_m times ρ^-3, time derivative also changes all these weights; existing finite far pressure source action alone neither bounds the endpoint of its derivative nor all covariances. For fixed source kernel one may use actual P/C/V signed master and whole known subtractions unchanged. The micro jerk allocation above does not prove a weighted critical amplitude endpoint or uniform signed full near-source jerk. In particular no claimed global cumulative feedback of the remaining strong scalar sector. Original ¾D3 whole.
