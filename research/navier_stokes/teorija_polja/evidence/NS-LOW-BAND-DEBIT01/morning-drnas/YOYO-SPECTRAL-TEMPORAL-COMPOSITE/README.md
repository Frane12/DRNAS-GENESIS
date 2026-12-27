# DRNAS YOYO — temporal/spectral variance, signed flux and joint recharge

24 Dec 2026. Combined exact derivation for requests temporal w dynamics, multiscale signed flux, and spectral variance. Prior results: mobile archive 4bb1c6d26cf3002471ad2d1d0289306d593a4405, temporal independent audit dec41c35efb4c4d0ce802b58aa00277d1a92d1b3, local/heat reserve a4917293ea04bcc2177788627deb908cda17a4dd, S_B 66670c06ce15d38f8bf680ab2dd0e4aff0f14b7f. N256 pinned run continues from original t2.8 checkpoint. No new unrelated trajectories. Smooth NS prefix only; periodic mean-free (as simulations) or sufficiently decaying R³. On R³ statements using inverse Laplacian negative norm require finiteness of that norm.

## Common convention and correction

Use E=||u||²/2, Z=||ω||²=||∇u||² (**twice earlier Z**), c=curlω=−Δu, w=u_t, W=||w||²/2, L=u×ω, A=Lσ (Leray projection). D=ν||c||², P=<c,A>, H=P−D=Z′/2, E′=−νZ. Define J density H_+²/Z³; old J density is 8 times this. Earlier S_B uses old Z_old=Z/2, λ_old; same geometric speed threshold is λ_w Z with λ_w=λ_old/2. For E,Z>0. Zero flow trivial. H, P, D themselves unchanged.

e_k=|û|²/2, T_k=Re(û*·A_hat) (common Fourier/Parseval weight integrated/summed). Then e_k′=T_k−2ν|k|²e_k and ΣT_k=0. For frozen radial K, E_>=Σ_{|k|>K}e_k, Z_>=2Σ_{|k|>K}|k|²e_k, Π=Σ_{|k|>K}T_k:
    Q(K)=Π−νZ_>=E_>′=<u_>,w_>.
    H=2∫₀∞ K Q(K)dK.
The earlier alternative R=Π−2νZ_> satisfies 2∫ K R=H−D, NOT H. Thus it cannot bound H_+ by dropping D. No double-counting. J+=4∫(∫ K Q)_+²/Z³ dt. On smooth fields interchange via absolute spectral convergence; on finite Fourier state identities are algebraic.

## 1. Complete signed flux evolution

Frozen-cut derivatives:
    Π′=<w_>,A>+<u_>,Pσ(w×ω+u×curl w)>,
    Z_>′=2<∇u_>,∇w_>>,
    Q′=Π′−2ν<∇u_>,∇w_>>
       =||w_>||²+<u_>,w_{t,>}>,
    R′=Π′−4ν<∇u_>,∇w_>>.
Pressure is determined by −Δp=tr((∇u)²), −Δp_t=2tr(∇u∇w). Its pure gradient has zero spectral work on each divergence-free frozen projector; it remains in full velocity and temporal dynamics, not an independent extra energy source.

On disjoint orthogonal shells u_j, transport exchange T_jk=−<u_j,(u·∇)u_k>=−T_kj by incompressibility. Π is exactly sum over j outside, k inside; high-high exchanges cancel in that cutoff. T_jk′ has the three product derivatives of u_j, advecting u, and u_k. These paired derivatives are skew too. No individual shell assumed monotone. For w_j, linearized equation w_t=−Pσ[(u·∇)w+(w·∇)u]+νΔw. Shell energy derivative contains skew advection −<w_j,u·∇w_k>, skew rotation −<w_j,Ω w_k>, symmetric deformation −<w_j,S w_k>, and −ν||∇w_j||². Thus only symmetric strain and dissipative terms survive globally; intershell transfers cancel exactly. These are signed budgets, not absolute triangle estimates of every shell.

Moving hard cutoff on periodic lattice has crossing jumps; formulas Q′ above are frozen, never the derivative of Q(K(t),t). Smooth or continuous-weight stock below handles movement explicitly.

## 2. A closed multiscale low-cutoff component (growing cutoff, not fixed)

Using Sobolev and Bernstein on low Fourier projector:
    |Π(K)| = |<∇u_≤,u⊗u>| ≤ C K^(3/2) E Z^(1/2).
Reason: ||∇u_≤||₃≤C K^(3/2)||u||₂, ||u||₃²≤C E^(1/2)Z^(1/2).
For K*=κ Z^(3/7), define Hlo=2∫₀^{K*} KQ(K)dK and Hhi=H−Hlo, with signed summation inside. Then
    (Hlo)_+ ≤ C E Z^(1/2) K*^(7/2),
    ∫ (Hlo)_+²/Z³ dt ≤ C κ^7 E0³/ν.
This is uniform through all records and times of smooth existence; no assumption on cutoff monotonicity needed for this pointwise bound. The layer-cake split is precisely a clipped versus excess spectral moment, not a second copy of dissipation: each mode has weights min(|k|²,K*²) and (|k|²−K*²)_+, whose sum is |k|².

Let Yhi=Σ(|k|²−K*²)_+ e_k. The continuous clip remains continuous at lattice crossings and chain rule a.e. gives
    Yhi′=Hhi−2K*K*′ E_>,
    (1−α)H=Hlo+Yhi′, α=(12/7)K*² E_>/Z∈[0,6/7].
This exact drift control follows from K*′=(6/7)K*H/Z and E_>≤Z/(2K*²). No sharp cutoff crossing omitted. It retains high stock growth; does not yet bound it.

Define g=H/Z and v=w−gu, so <∇v,∇u>=0. Let γ=Σ min(|k|²,K*²)|û|²/Z∈[0,1] and ψ(k)=min(1,K*²/|k|²) at k≠0. Then
    Hlo=γH+< (ψ−γ)∇u,∇v>,
    |Hlo−γH|²≤ Z γ(1−γ)||∇v||².
The last is weighted variance of 0≤ψ≤1. For γ≥γ0>0, H_+²/Z³≤2(Hlo)_+²/(γ0² Z³)+2(1−γ)/γ ||∇v||²/Z². This precisely connects the two budgets through actual shape evolution. It is not a uniform lower bound on γ: high concentration can move gradient energy above K*. No extra allocation of ||∇v||².

## 3. Temporal shape and spectral dispersion

Exact:
    W′=−<w,Sw>−ν||∇w||²,
    H′=||∇w||²+<c,w_t>,
    F=W/Z², F′=W′/Z²−4g F.
For each shell set Z_j=||∇u_j||², H_j=<∇u_j,∇w_j>, g_j=H_j/Z_j when Z_j>0. Weighted orthogonal decomposition:
    ||∇w||²=H²/Z + Σ Z_j(g_j−g)² + Σ||∇w_j−g_j∇u_j||².
For Z_j=0, H_j=0, keep ||∇w_j||² in the last sum. Thus the dispersion and internal shape reserve are explicit nonnegative parts of one dissipation, not separate copies.

Moreover cross-strain ∫u·Sv=½∫v·(u·∇)u=−½<v,A>. Since <v,c>=0, <v,A>=<v,w>=2W+gνZ (using <u,w>=−νZ). And ∫u·Su=0. Expanding w=v+gu gives exact cancellation:
    W′=2gW−<v,Sv>−ν||∇v||²,
    (W/Z)′=(−<v,Sv>−ν||∇v||²)/Z.
The apparent longitudinal dissipation νH²/Z in the original W equation is exactly cancelled by one source component in this shape form. It must not be used again as a free debit. Record-normalized W/(ZM) removes increasing normalized stock due solely to Z decreasing, with nonnegative running-max drift. The actual shape strain remains signed.

A further coercivity: η_inv=||(-Δ)^−1/2 u||²−4E²/Z≥0 (mean-free finite inverse norm); Xi=Z η_inv/(4E²). Project ∇(-Δ)^−1u orthogonally to ∇u and use <u,v>=−νZ−2E g:
    (νZ+2E g)² ≤ η_inv ||∇v||².
If Xi=0, only g=−νZ/(2E) is possible. For H>0 and Xi>0, ν||∇v||²/Z²≥(ν/Xi) H²/Z³. This is a true positive shape debit on bounded inverse spectral spread, not a proof Xi bounded across all records.

## 4. Spectral variance: genuine feedback sign

Use m=Z/(2E), spectral probability p=e_k/E, X=|k|², V=E_p[(X−m)²], r_s=V/m²≥0, η=P/D (not the inverse spread Xi), M3=E_p[(X−m)^3], B_V=Σ (|k|²−m)² T_k/E. Then
    m′=P/E−2νV = 2νm²[η(1+r_s)−r_s],
    V′=B_V−2ν M3,
    D=2ν E m²(1+r_s),
    η′=P′/D+2νmη−2ηm′/m−ηr_s′/(1+r_s),
    b=m(1+r_s)=D/(νZ).
With X≥0, moment Cauchy E[X³]≥E[X²]²/m. Exact nonnegative defect C3=E_p[X(X−b)²] implies M3=C3+V²/m−mV. Substitution gives
    r_s′=B_V/m²−2ν C3/m² + 2νm r_s(1+r_s)(1−2η).
During H>0 (η>1), BOTH last terms are nonpositive, regardless of sign of M3. This is an exact relative spectral self-brake; B_V may still replenish it. During decay η may be ≤.5 and drift need not be favorable. No monotonicity assumed.

A joint gradient cost of moving the enstrophy-weighted mean b:
    f=∇(c−bu), <f,∇u>=0, ||f||²=2E C3,
    b′=2< f,∇w >/Z = 2< f,∇v >/Z.
For C3>0, exact orthogonal projection:
    ||∇w||²=H²/Z + Z² b′²/(8E C3)
              + ||∇v−(Z b′/(4E C3))f||².
For C3=0, b′=0. This is a real temporal price for changing spectral gradient frequency, but a large C3 lowers the price; tiny energy at high |k| can indeed do that. This decomposition and the earlier shell variance decomposition are alternative ways to split the SAME temporal dissipation, not additive. If B_V rewritten via w, its νC3 term exactly cancels the −2νC3 debit in that representation; do not infer a new independent reserve from the two forms.

## 5. A joint nonnegative composite with exact mixed viscous cancellation

Lσ=A=w+νc. Differentiate its actual definition:
    A_t= Pσ(w×ω+u×curl w)
        = −Pσ[(u·∇)A+(A·∇)u]+νΔ A−2ν Pσ C_mix,
    C_mix=Σ_j ∂_j u×∂_j ω.
Uses c×ω+u×curl c=−ΔL+2C_mix and the rotational form of linearized nonlinearity. Dot with A:
    (||A||²/2)′=−∫A·SA−ν||∇A||²−2ν<A,C_mix>.
Define the independent nonnegative composite
    Ψ=||A||²/2+ν²||c||² = W+νH+3νD/2.
Equality follows from ||A||²=2W+2νH+νD (P=<c,A>). The user cancellation (νH+W)′=ν<c,w_t>−∫w·Sw is exact; Ψ is a nonnegative completion. Since c_t=−Δw, d(ν²||c||²)/dt=2ν²<∇c,∇w>. This cancels the mixed viscous cross in −ν||∇A||² **exactly**, giving:
    Ψ′ + ν||∇w||² + ν³||∇c||² = J_source,
    J_source=−∫A·SA−2ν<A,C_mix>.

In terms of v and f,
    ||∇A||²=Z(g+ν b)²+||∇v||²+2ν² E C3+ν Z b′;
the b′ cross also cancels in Ψ, leaving temporal and higher spectral dissipation on the left. This is an exact joint nonlinear/deformation/viscosity ledger, not assuming Ψ decreases. Do not retain both cancellation forms as separate debits.

Record envelope M=max_{s≤t} Z(s), Φ_M=Ψ/M²≥0:
    Φ_M′+ν||∇w||²/M²+ν³||∇c||²/M²
          +2(M′/M)Φ_M=J_source/M².
The running-max term never produces artificial positive recharge on decreasing Z. The first debit dominates νH²/(Z M²), equal to ν times the desired action density on advancing records. This is sufficient for a regularity route if its high source can be bounded: log(M/M0)=2∫_rec H_+/M ≤2(∫_rec H_+²/Z³)^(1/2)(∫Z)^(1/2), then finite enstrophy and standard H¹ continuation. This would not prove the stronger full J+ off records without additional argument.

With previous old normalization S_B and λ_old, Λ=||u×ω||²≤(S_B+2λ_old)Z_old². Hence
    N=||A||²/(2Z²)
     =F+ν²(1+r_s)(2η−1)/(4E)
     ≤ (S_B+2λ_old)/8.
On H>0 this controls F, r_s and relative efficiency jointly where S_B bounded. Moreover H_+²/Z³≤N² Z/ν², so on N≤K_N, regardless of S_B, action ≤K_N² E0/ν³. This is another genuine bounded time sector (gradient part of L can make S_B high yet N low). No assertion that N bounded universally.

### Closed low-amplitude component in Ψ ledger, high source kept signed
Integrate C_mix by parts once, retaining full actual fields throughout:
    J_source = −<u×A,curl A> + 2νΣ_j<∂_j A,u×∂_jω> − 2ν<A,u×curl c>.
This uses the identity −<A,SA>=−<u×A,curl A>. The expression is linear in its explicit u slot; clip ONLY this slot: u_l=min(1,√(λ_w Z)/|u|)u and u_h=u−u_l (at u=0 define u_l=0). Neither is asserted a solution. No differentiation of a clipped factor is done. Keep joint signed high remainder J_h as the same three contractions with u_h.

Let B_norm²=||∇w||²+ν²||∇c||², A_norm=||A||+ν||c||; ||∇A||≤||∇w||+ν||∇c||, ||∇ω||=||c||, ||curl c||=||∇c||. Hence
    |J_l| ≤ 5||u_l||∞ A_norm (||∇w||+ν||∇c||)
          ≤10√2 √(λ_w Z)√Ψ B_norm
          ≤ θν B_norm² + (50λ_w/(θν)) Z Ψ
for any fixed 0<θ<1. Divide by M². Finite energy closes the integrating factor a(t)=exp(−50λ_w/(θν)∫₀ᵗZ), with a≥exp(−50λ_w E0/(θν²))>0. Precisely,
    (a Φ_M)′+(1−θ)ν a B_norm²/M² +2a(M′/M)Φ_M ≤ a J_h/M².
This closes the LOW amplitude source as a full cumulative Gronwall estimate, retaining a fixed positive fraction of both dissipations; no duplicated payment. The high remainder is the exact joint signed excess, not absolute sum of three high terms. If u_h=0 on the whole trajectory, record action bound follows outright. On all smooth solutions, only the stated low source is closed; the high source remains.

Stronger partial observation: via Hölder/Sobolev the same high contractions obey |J_h|≤C||u_h||₃ B_norm². Whenever this critical tail is small enough, it can also be absorbed in a further fixed fraction of the existing debit (choose fractions once). No claim that it remains small for every initial datum. Standard clip gradient estimate yields Young remainder ∝||u_h||₆⁴ Ψ; kinetic energy bounds time integral of the first power of high-region gradient energy, not its square. This is the precise unresolved high-tail coupling. The high amplitude set contains the high transverse velocity B of earlier S_B but may also contain velocities parallel to ω, so S_B≤K does NOT automatically imply J_h small. Restricting Ψ to S_B>K would produce derivative (moving time-selector) terms at crossings; do not sum episodes and ignore those recharges.

## 6. Numerical independent evidence

All six original user mobile releases and 30 fields verified in prior panel commit 4bb1c6d26cf3002471ad2d1d0289306d593a4405; the same projected continuum reconstructions used for cubic transfer here (native N>3K, exact active-mode cubic pairing). Independent temporal audit of 11 existing fields at commit dec41c35efb4c4d0ce802b58aa00277d1a92d1b3. No new time integrations. Native MAC history shells separately use MAC eigenvalues; radial bin cutoff is approximate physical-frequency grouping, and exact logged H is sum P−D, not center-bin layer-cake approximation. All source hashes in parent panels. Local numerical near-zero H signs are sensitive to spatial operator; do not assert physical transitions there.

N192 continuous Fourier field, new Z normalization:
| t | H | H_low(K*=Z^(3/7)) | H_high | γ | r_s | η | variance source B_V/m² | signed variance debits combined |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2.0|1.46758|−.012936|1.48051|.52706|6.42658|3.43416|25.64580|−23.16983|
|2.4|2.03082|+.020920|2.00990|.46327|7.61020|2.80520|32.50458|−28.29414|
|2.8|2.23523|+.070187|2.16505|.40429|9.58078|2.00857|50.49836|−46.24097|

Thus r_s′ remains positive 2.47597→4.21044→4.25739 despite rising total negative variance debit. At 2.8 that debit is ~91.6% of the positive source; not a bound for future. New b 41.971→62.151→97.547 and b′ 37.976→69.728→94.879. The would-be double counted R layer at 2.8 gives .0189863 instead of true H=2.2352342, an important numerical check of the convention. At t2.8 Q′ frozen can be positive at k8,32,64 even though H′ is negative. No universal decline of cutoffs.

Native logged shell data: matched MIX96/128 ν=.02 at physical k>=4, sampled peak Π times .462/.540 and peak kinetic dissipation times 1.203/1.279, delays .741/.739. TG at k>=4 the corresponding lags are about 1.43/1.41. MIX160 k>=4 peak transfer .548, peak dissipation 3.038. This is evidence of time-delayed dissipative response in these runs, not a theorem about lag order on arbitrary data. Coarse sampled-time quadrature defects for stock changes included in logged_summary.json. Shell sum H error ≤1.92e−7 and T sum residual ≤5.2e−9 native FP32. Files: mobile_flux.json, n192_flux.json, logged_summary.json and flux.py reproducible from verified original zips; do not interpret sparsely logged zero crossings as certified evolution.

Temporal full N192 audit:
- H′ ~+1.50249,+1.13982,−.085593, W′ +.219567,+.428815,+.610226; F′ −.001045,+.000188,+.000151. Ψ grows .237395→.363032→.589240 even while H′ reverses. Thus no monotonicity of the new composite is presumed or established.
- Within-shell shape mismatch accounts for ~95.25%,97.45%,99.32% of ||∇w||², while between-shell scalar spread shrinks. q_w>0.5 volume 7.476→5.447→3.188%, W fraction .3595→.3093→.2558, **signed W′_B** .1756→.3642→.6765 increases. This is the actual refeeding obstruction, not ruled out by sector shrinkage.
- MIX160 consecutive captured t1.632081/1.634691 have H>0, F′<0, q_w complement empty on reconstructed field; near-time finite differences vs formal tangent agree in directions but differ 20–50% for some higher derivatives. No native temporal certification. Late MIX160 t6.04 H<0 and W′<0, but large within-shell mismatch remains. TG96 late t15.7818 H<0, W′<0 yet F′>0 from normalization. Thus neither positive F′ nor negative H alone identifies physical refill or guaranteed final regular tail.

## 7. What is actually closed / what is not

Closed: correct signed flux and cutoff drift; uniform low cutoff action for K*=κ Z^(3/7) without repeated dissipation; exact shell and spectral-growth temporal decompositions; two negative variance terms on active η>1; nonnegative temporal/spectral composite with mixed viscous cancellation; low-amplitude part of its coupled source paid with a retained fraction and finite energy Gronwall. Earlier S_B≤K and nonlinear stock N≤K cover actual bounded time subsets. No proven bound on the signed high-amplitude remainder J_h or its joint pressure/geometry/S_B recharge over arbitrarily many records. No global regularity claim. This is a concrete remaining source in a full coupled balance, not a renamed open theorem.
