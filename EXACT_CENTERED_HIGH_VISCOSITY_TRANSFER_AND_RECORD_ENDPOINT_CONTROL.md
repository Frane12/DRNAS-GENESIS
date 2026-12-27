# Centered higher viscosity through full history: exact transfer, distribution comparison, and record-weighted endpoint control

Status: PROVED exact signed high-viscous transfer and a uniform upper bound on its true endpoint/weight terms under an explicit weakened record weight. OPEN joint pressure/deformation/gradient covariance production and critical transfer. No new J_E/A or 3D3/4 debit.

Use raw U,Z,A, q=Sω, P=∫ω·q, p_e=P/Z, k=Y/Z, m=A/Z, normalized enstrophy density ρ=|ω|²/Z, j=(ω·q)/Z, d=|∇ω|²/Z, f=j−νd, g=f−kρ. In actual material labels D_t becomes label time derivative and diffusion div_a(m_metric∇_a); spatial contractions written below in physical coordinates. Take b=h'(ρ), e.g. b=log(1+ρ/ε) for fixed ε>0, B=∫ρb, C=∫b g; smooth finite-prefix norms and justified integrations by parts. No future regularity or lower bound on ρ assumed.

## Exact gradient-density covariance and high-viscous transfer

Define D=d−mρ (centered gradient-density polynomial), C_d=∫bD. Using D_t∇ω=∇q+νΔ∇ω−∇ω A_mat, exact
 D_t d=νΔd+T_d−2k d,
 T_d=(2/Z)[∇ω:∇q−∇ω:(∇ω A_mat)−ν|∇²ω|²],
 m'=∫T_d−2km.
Together with D_tρ=νΔρ+2g this gives
 D_t D=νΔD+T_d−(∫T_d)ρ−2kD−2m g.
In particular ∫D=0 and the actual centered covariance obeys
 C_d'=∫(b−B)T_d−2k C_d−2m C+2∫b' D g
       −ν∫b''D|∇ρ|²−2ν∫b'∇ρ·∇D.
Raw centering derivative is
 B'=−ν∫(2b'+ρb'')|∇ρ|²+2∫(b+ρb')g,
 and C_d'= (∫bd)'−B'm−Bm'. Thus no freezing of B or denominator and no reset at changing density configurations. For b=log(1+ρ/ε), positive centered high source sector is exactly ρ>ρ_c=ε(exp B−1); moving threshold derivative ρ_c'=ε exp B B' retains true signed B dynamics.

Define actual high centered viscous source
 V_h=(2ν²/Z)∫(b−B)|∇²ω|².
It equals exact full signed expression
 V_h=−ν C_d'+ν[ (2/Z)∫(b−B)(∇ω:∇q−∇ω:(∇ω A_mat))
                −2k C_d−2m C+2∫b'Dg−ν∫b''D|∇ρ|²−2ν∫b'∇ρ·∇D ].
For any AC time weight w, its integrated derivative contribution is exactly
 −ν[w C_d]_0^t+ν∫₀ᵗ w' C_d.
All history and record activation terms retained. This is a true transfer into gradient-density covariance derivative, not a bound for the other signed terms.

## Partial uniform endpoint/weight control using actual sign, not absolute covariance

Let M=max past Z, L=log(M/M0), w(M)=M^-2(1+L)^(-p), p>2. Since d≥0 and b≥0, C_d≥−Bm globally, without upper bound on C_d. At actual growing record endpoints, Z=M,Z'≥0, full enstrophy inequality gives A≤C_P⁴ν^-4 Z³ where |P|≤C_P Z^(3/4) A^(3/4), hence m≤C_P⁴ν^-4 M². Prior Jensen and Sobolev estimate for normalized density gives B≤C0[1+log(M/M0)] on growing records, with constants dependent on ν,ε,M0 and Sobolev constants. To verify directly: B=∫ρ log(1+ρ/ε)≤3log(1+ε^-1/3∫ρ^(4/3)), while ∫ρ^(4/3)≤C Z^-1/2 A^1/2≤Cν^-2 M. No assumed vorticity maximum.

Therefore endpoint upper bound −w C_d≤w Bm≤C(1+L)^(1−p) on growing records. The initial endpoint ν w0 C_d(0) is finite for fixed smooth initial data. Since w'≤0 and nonzero only on increasing records, w' C_d≤(−w')Bm. Exact
 −dw/dM=M^-3[2(1+L)^(-p)+p(1+L)^(-p−1)].
Hence ∫(−w')Bm≤C∫₀∞[2(1+L)^(1−p)+p(1+L)^(-p)]dL<∞ for p>2. Substitution uses actual monotone AC M and handles arbitrarily many record episodes. This closes the UPPER bound of the endpoint and moving-weight terms at growing record endpoints, without any control of positive C_d. It is not a two-sided bound and not stated at arbitrary off-record terminal times. The weaker weights p≤2 are not proved by this particular estimate.

The remaining integrals of true deformation and mixed gradient/pressure covariance in V_h are not bounded by the above. Neither b−B sign nor k,C,g,D signs are assumed. The explicit weakened weight w cannot be removed or identified with original alpha I_b without a matching dynamic proof.

## Alternative exact cancellation into stretching covariance (no free gain)

Let G_j=j−p_eρ=g+νD, C_j=∫b G_j=C+νC_d. Exact T_j=[|q|²−2ν∇ω:∇q−ω·div F_tensor]/Z, D_t j=νΔ j+T_j−2k j, p_e'=∫T_j−2kp_e. Then
 D_t G_j=νΔG_j+T_j−(∫T_j)ρ−2kG_j−2p_e g.
For b=log(1+ρ/ε), r=ρ+ε, v=logr, I=∫r|∇v|², define J_s=C_j+νI/2 = previous J+νC_d. Using exact Fisher identity gives
 J_s'=∫(b−B)T_j−2k C_j−2p_e C+2∫G_j g/r
       −ν∫r∇v·S∇v−ν²∫r|Hess v|²
       +ν²∫D(|∇v|²+2Δv).
The explicit higher viscous |∇²ω|² term has canceled EXACTLY with the physical gradient-density covariance derivative; remaining actual migration term DΔv cannot be set zero. Indeed
 −r|Hess v|²+2DΔv=−r|Hess v−(D/r)I|²+3D²/r,
 2G_j g/r=2(G_j−νD/2)²/r−ν²D²/(2r).
These yield remaining positive 5ν²D²/(2r) plus the signed D|∇v|², pressure, stretch and Fisher strain. Completing both squares is NOT a free bound. D is the actual excess local gradient density, not assumed small, and includes orientation and amplitude. No division at zero because r≥ε. The alternative removes a specific high-derivative expression but does not close its original cumulative effect.

## Higher-curvature density and actual redistribution

When B3=∫|∇²ω|²>0 define σ=|∇²ω|²/B3. If B3=0, V_h=0 and this normalization is unnecessary. Then exact high source comparison
 V_h=(2ν²B3/Z)[E_{σ da} b(ρ)−E_{ρ da} b(ρ)]
     =(2ν²/Z)∫₀∞ b'(s)[∫_{ρ>s}|∇²ω|²−B3∫_{ρ>s}ρ]ds.
This is the signed full family of actual density level comparisons, with no regular-level assumption. Negative sign corresponds to curvature concentrated on lower density in this weighted mean (as in verified cusp), positive sign to higher mean density. Stochastic ordering between the two evolving distributions is not established by this identity.

Actual Hessian H_ij=∂ijω (vector-valued) satisfies
 D_t H_ij=∂ij q+νΔH_ij−∑k[A_{ki}H_kj+A_{kj}H_ik+(∂ij u_k)∂kω],
 A_ki=∂i u_k.
Thus if F_H denotes the nonviscous right-hand tensor, h_H=|H|², then
 D_t h_H=νΔh_H+2H:F_H−2ν|∇H|²,
 D_tσ=νΔσ+2(H:F_H−ν|∇H|²)/B3−(B3'/B3)σ.
The mean source is fixed by actual B3 derivative, not a separate forcing. q=Sω and its derivatives contain the actual pressure/deformation dynamics; these higher derivatives are used only in identities on smooth prefixes, not assumed uniformly bounded. Relative redistribution of σ and ρ, with common material metric, is an actual dynamical problem; no monotonic ordering follows.

A proof of cumulative high-viscous compensation requires a true upper estimate of the full signed joint terms, including positive high-density contributions, through the same history and correct critical weights. The verified compact cusp gives one concrete local negative mechanism, not universal sign. The weighted endpoint estimate and exact transfer above do not solve the original I_b source nor justify reuse of existing dissipative squares. GLOBAL REGULARITY — OPEN.

For completeness put G_σ=2(H:F_H−ν|∇H|²)/B3−(B3'/B3)σ, so ∫G_σ=0, D_σ=σ−ρ. Then D_tD_σ=νΔD_σ+G_σ−2g. The actual scalar mismatch C_σ=∫b(ρ)D_σ, with V_h=(2ν²B3/Z)C_σ, obeys exact
 C_σ'=∫b(G_σ−2g)+2∫b'D_σ g−ν∫b''D_σ|∇ρ|²−2ν∫b'∇ρ·∇D_σ.
Thus the curvature-weighted density distribution and enstrophy-weighted density distribution have a true dynamical source/diffusion mismatch, not a static ordering. At a crossing C_σ=0 the right side is still fully signed. Differentiating V_h further would additionally include the actual derivative of B3/Z; no frozen denominator. This identity does not assert an inward sign or bound the new higher-gradient source.
