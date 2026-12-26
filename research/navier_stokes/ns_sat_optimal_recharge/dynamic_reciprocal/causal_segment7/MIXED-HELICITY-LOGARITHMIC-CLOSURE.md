# Exact mixed-helicity recharge and a closed logarithmic-effective-feeding sector
Scope: every smooth, unforced incompressible R³ NS prefix with ν>0 and finite energy; initial smooth finite Sobolev data. The periodic archive check below is a diagnostic only, never a continuum proof. Notation E=||u||²/2, Z=||ω||², D=ν||Δu||², H=Z'/2. M=max_{s≤t}Z(s), L=log(M/Z(0)). Work with the full Leray equation and orthogonal helical projectors u=u_++u_−, ω_±=curl u_±=±Λu_±; zero frequency harmless.

## 1. Exact paired recharge, including every helical interaction
A_±=||Λ^{1/2}u_±||²/2 ≥0, B_±=||Λ^{3/2}u_±||²; A=A_++A_− and B=B_++B_−. Since projected pressure is orthogonal to ω_±, and cross products are perpendicular to their own vorticity factor, the full equation gives
    A_+' + νB_+ = T,
    A_−' + νB_− = T,
    T = ∫ u·(ω_− × ω_+) dx.
In particular A' + νB = 2T. This is an unsigned critical-helicity stock and a common actual nonlinear exchange, not total kinetic energy or a second physical use of its heat. Signed helicity yields (A_+−A_−)' = −ν(B_+−B_−).

More explicitly with C[r;s,t]=∫ω_r·(u_s×ω_t), r,s,t ∈ {+,−}, all four terms with r=t vanish exactly. The other four obey C[+;s,−] = −C[−;s,+] separately for each advecting sign s. For the existing audit helical channel columns h_r_st = 2C[r;s,t], zeros are p_pp,p_mp,m_pm,m_mm; paired identities h_p_pm+h_m_pp=0 and h_p_mm+h_m_mp=0. Thus the common A_± source is (h_p_pm+h_p_mm)/2. No individual mode is prohibited, all nonlinear outputs and Leray projection retained; the equality is global after combining complete interactions. Both homochiral populations may have large local transfer; only their signed global critical stock inputs vanish separately.

## 2. Necessary *net* exchange for arbitrarily many records
Using Hölder and Sobolev on R³, ||S||_3≤C√B and ||ω||_3²≤C√Z||∇ω||_2. Consequently
    H=P−D ≤ C√B √Z ||∇ω||_2 −ν||∇ω||_2² ≤ C_1 B Z/ν,
    (log Z)'≤2C_1 B/ν.
At actual dyadic record t_N with Z(t_N)=2^N Z(0), integrate (including all negative episodes):
    ∫_0^{t_N} B ≥ cν N log 2,
    2∫_0^{t_N} T = A(t_N)−A(0)+ν∫ B ≥ cν² N log 2−A(0).
No sign assumption on T; no per-cycle replacement of signed transfer by magnitude. If infinitely many records approach finite T*, the net mixed-helicity exchange necessarily grows at least linearly with L. This is an independent necessary diagnostic, not equivalence to the full extreme J_r action.

## 3. Closed sector: effective mixed recharge no faster than logarithmic records
Define a **signed** local effective velocity
    θ = 2 u·(ω_−×ω_+) / (|ω_+|²+|ω_−|²),
with θ=0 where denominator zero. Then T=(1/2)∫θ(|ω_+|²+|ω_−|²) and ∫(|ω_+|²+|ω_−|²)=Z exactly by orthogonality. This explicitly couples speed, mixture of both helical signs, and orientation. For every fixed finite κ≥0 let the single moving physical sector Gκ={θ≤κ(1+L(t))}; do not impose a sign lower bound there. The exact complementary contribution is T_ext=T−T_G. The closed signed upper estimate
    ∫_0^t T_G(s) ds ≤ (κ/2) ∫_0^t (1+L(s)) Z(s) ds
uses the one physical budget ∫Z≤E_0/ν; no extra dissipation. If L(t_N)→∞, the right side is o(1+L(t_N)): split at any fixed earlier record t_m, bound the early piece by (1+L(t_m))E_0/ν; the later piece divided by 1+L(t_N) is bounded by the energy-budget tail ∫_{t_m}^{T*} Z→0. No monotonicity of θ, T or Z has been assumed. No derivative of the moving mask is taken, so there is no dropped boundary term. This is an actual all-reactivation sector bound, not a local sign restriction.

Combining sections 2 and 3, every hypothetical finite-time singular record sequence must satisfy
    liminf_N (∫_0^{t_N} T_ext)/(L(t_N)) ≥ cν²/2 >0
for every fixed κ. In particular a bounded effective rate θ, or even θ bounded above by κ(1+L) along the whole trajectory, is sufficient to exclude a finite-time singularity via the H¹ continuation criterion. This does not claim that arbitrary NS solutions obey such an effective rate bound; the extreme sector is precisely where a new physical cancellation/cost estimate is needed. The bound closes the subcritical mixed-feeding sector without spending remaining common V=B⁰ gradient heat.

## 4. Audit and what remains
Existing full helical archive 51649829510 contains per-channel signed helicity sums and resolved field SHA. Check the four zero and two pair identities directly from actual JSON, with a robust scale (sum of absolute channel and shell contributions, not division by a nearly-zero net helicity). No new integration; separate lanes/dt; do not infer pointwise θ from shell-only data. The next verification also repairs nearly mirror-symmetric TG helicity diagnostics; such fields can have essentially zero signed total helicity despite individually large opposing contributions. The critical stock recharge is distinct from energy flux and from normalized record action. The generic extreme mixed rate and full O(1+L²) J_r closure remain open. No global regularity claim.