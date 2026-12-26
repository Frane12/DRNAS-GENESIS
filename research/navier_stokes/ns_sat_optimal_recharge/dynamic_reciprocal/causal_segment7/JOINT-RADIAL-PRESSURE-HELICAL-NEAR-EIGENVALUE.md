# Joint radial transport and pressure: exact Leray cancellation in comparable near-equal-helicity input bands
25 Dec 2026. A uniform new energy-paid bound for a precisely specified part of the full unmasked joint pressure/transport source, not a unilateral pressure bound and not yet a deduction from the actual masked R_rem. Preserve all prior signed identities, velocity history and 3/4 D3. This shows why pressure and radial/transport cannot be estimated as independent sources.

## 1. Exact full material pair
h=|u|u, T scalar selfadjoint receiver, g=∇p=-P_long(u·∇u), B=u·∇u. On smooth unforced solenoidal R³ field, define Ψ=Dh(u)T u+T h. Then P(T,g)=−⟨Ψ,g⟩ and full advective stock part C(T)=−⟨Ψ,B⟩. The latter is EXACTLY ⟨h,u·∇Tu⟩+⟨∇Th,u⊗u⟩ after common incompressible integration by parts. The exact filtered radial kernel identity of ea55a5... is its real-space representation. Since B=∇(|u|²/2)−u×ω, we get
              P(T,g)+C(T)=⟨Ψ,P_Leray(u×ω)⟩.
For any projection I on the common Fourier OUTPUT of B and g, the same identity holds for jointly projected sources, with I*Ψ as test; one cannot project only the pressure and assert the cancellation. No time derivative or moving mask is involved in this instantaneous source split. Full material pressure/transport interaction removes every longitudinal convective component before estimating any magnitude.

## 2. Exact equal-curl cancellation and thin same-helicity bands
On each real wavenumber dyad K≤|k|<2K (fixed nondimensional reference; K runs over all powers of 2), partition radial interval into disjoint subintervals of relative width ≤η_K=[Q(1+log(2+K))]^-1, with Q=M/Z0≥1. For each subinterval b and helicity s=±, let v_b=P_{b,s}u. Real sign convention P_s(-k)=conj P_s(k); helical orthogonality and solenoidality ensure ∑_b Z_b=Z, Z_b=||∇v_b||₂². For each b choose K_b its lower radius. Then
P_Leray(v_b×curl v_b)=P_Leray[v_b×(curl−sK_b)v_b]
exactly, as v_b×v_b=0. Equivalently Fourier symmetric triad coefficient for same pair is (s_q |q|−s_p |p|)/2 multiplying the projected cross product. Equal curl eigenvalues give zero joint forcing, even when separate pressure is nonzero. Near equal eigenvalues need not vanish but are small by their actual radial gap.
Let e_b=(curl−sK_b)v_b. Parseval:
||e_b||₂≤Cη_K √Z_b, ||∇e_b||₂≤Cη_K K√Z_b,
||v_b||₆≤C√Z_b (homogeneous Sobolev). Hence ||e_b||₃≤Cη_K K^1/2√Z_b by L²/L⁶ interpolation and
||W_b||₂=||P_Leray(v_b×curl v_b)||₂≤Cη_K K^1/2 Z_b.
Note B_b=(v_b·∇)v_b, g_b=−P_long B_b actual same input pair full pressure force; −(B_b+g_b)=W_b. Sum same-band self input pieces and all cross pieces exactly to recover full B and pressure; opposite signs and cross-bin pairs not included in this proof. No orthogonality of nonlinear outputs assumed.

## 3. Uniform full joint action on comparable receiver and pressure-output dyads
For each shell r_j=R0 2^-j, restrict original scalar receiver (full increment, or high constant on its actual support) to λ≤|k|<2λ; coefficient bound a_{jλ}=C min(1,(r_jλ)^2). All current exterior/receiving complements may be inserted as even contractive Fourier masks or bounded scalar factors. Take common output projection I on |ξ| comparable to receiver λ, with λ comparable to K_b input dyad (e.g. λ/K_b in a fixed [1/4,4]; actual pressure output from these b has |ξ|≤4K). Use precisely the same I on B_b and g_b.
Actual h increments: ||δ_y h||₂≤C||u||₆||δ_y u||₃≤C |y|^1/2 Z. A smooth Fourier bandpass identically 1 on λ≤|k|<2λ has mean-zero Schwartz convolution kernel; integral of these increments yields ||P_λ h||₂≤Cλ^-1/2 Z (additional L² restrictions preserve it). Also ||T_{jλ}u||₃≤C a_{jλ} λ^-1/2√Z by Sobolev and spectral H¹ tail. Consequently ||I*Ψ_{jλ}||₂≤C a_{jλ}λ^-1/2 Z. Pairing actual full joint same-band source gives
 |⟨I*Ψ_{jλ}, W_b⟩|≤C η_K a_{jλ} Z Z_b
on comparable λ,K. Sum j first: Σ_j min(1,(r_jλ)^2)≤C(1+log(2+λ)). At fixed input dyad K only a bounded number of comparable λ. Then disjoint input bands b and helicities give
 Σ_{K,b,λ∼K,j} |joint pairing| ≤ C Σ_b η_K (1+log(2+K)) Z Z_b
 ≤ C Z²/Q ≤ C Z0 Z.
Integrating original kinetic energy balance gives uniform absolute action of this NEW full jointly projected pressure-and-transport sector, independent of the number of bins, frequency caps, times or reactivations. No separate absolute estimate of pressure/transport obtained here; no D3 or extra viscosity spent. Adaptive η_K used only to classify instantaneous bilinear input pairs (no differentiated spectral stock), and exact complements retain all other pairs.

## 4. Explicit limit: actual masked source and previous paid sectors
The actual master scalar pressure source is not solely full unmasked I g; its surviving pressure piece uses odd kernels with χ_s(x,z) based on FULL δ_z u. Earlier far/weak/near allocations were subtracted from full pressure. Likewise actual physical radial source has full kernel and prior signed/complement allocations. To transfer this joint full-source proof into the remaining master R_rem one must match exactly the corresponding pressure AND radial/transport components, reconstruct full scalar pressure first, and justify the overlaps. In particular χ_w|δ_z u|²≤A_j(r)|δ_z u| for the full increment does NOT imply the same for each modal δ_z v_b; source restriction may have cancellations across bands. Thus cannot silently subtract the previous weak mask on a per-helical-bin basis or claim it uniformly paid there. Nor can estimate per pair pressure sign from this full projected cancellation. This archive proves a genuine joint full-source bound, not a full masked residual allocation. No D3 debit, no regularity or obligatory turnover conclusion.
