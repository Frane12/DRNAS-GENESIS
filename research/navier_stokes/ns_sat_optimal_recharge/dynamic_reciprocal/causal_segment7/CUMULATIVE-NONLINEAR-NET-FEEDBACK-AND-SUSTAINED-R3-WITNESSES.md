# Joint net covariance feedback and rigorous adverse finite R³ histories
26 Dec 2026. **Exact signed joint differential identities and a genuine full-NS finite-history limitation.** No compulsory self-braking theorem, no infinite fixed-data divergence, no 3/4 D3 debit. All calculations on fixed unforced smooth NS prefixes unless an explicitly distinguished family of distinct initial fields is constructed. Follow ca4887b… and 6fea347b… and original critical master.

## 1. DOKAZANO: shared exact evolution C_N, V, nonlinear amplitude and χ
Set L=−Δ, m=A/Z, N=−𝓟(u·∇u), q=Lu−m u, n=∇N, r=∇q, w=∇u. F²=||n||², G²=||r||², K=⟨n,r⟩, C_N=K/A, V=G²/A, D=C_N−νV, P=⟨n,w⟩. α_A=A′/A. Prior exact identities:
 ⟨r,w⟩=0, m′=2mD, α_A=2D+Z′/Z, Z′/Z=2P/Z−2νm.
 J=∇[ℒ(N,u)+ℒ(u,N)−2νΣ_iℒ(∂_iu,∂_iu)], ℒ(v,w)=−𝓟(v·∇w).
 n_t=−νLn+J, r_t=−νLr+(L−m)n−m′w.
 Signed moment laws:
 K′=−2ν⟨∇n,∇r⟩+⟨J,r⟩+⟨n,(L−m)n⟩−m′P,
 (F²)′=−2ν||∇n||²+2⟨n,J⟩,
 (G²)′=−2ν||∇r||²+2⟨r,(L−m)n⟩.
 Therefore C_N′=K′/A−α_A C_N, V′=(G²)′/A−α_A V, (F²/A)′=(F²)′/A−α_A F²/A. χ=K/(FG) only away from zero norms; exact projected derivative in ca4887b…, undivided system remains valid at zeros. Full pressure projection in ℒ; transport/normalization not omitted.
 
Define feedback residual p_r=n−2νr (not fluid pressure). Completion of common vector square gives
 **D=(F²−||p_r||²)/(4νA)**,
 p_{r,t}=−ν Lp_r+J−2ν(L−m)n+2νm′w,
 ⟨p_r,w⟩=P.
 Consequently common J forcing cancels between two norm derivatives to precisely 4ν⟨J,r⟩. Using same normalizer and true centered derivative, define
 S_D=[⟨J,r⟩+⟨p_r,(L−m)n⟩−2ν⟨∇n,∇r⟩+2ν²||∇r||²]/A.
 Exact net evolution:
 **D′+2D²+2(Z′/Z+νm)D=S_D.**
Proof: D′=(K′−ν(G²)′)/A−α_A D=S_D−m′P/A−α_A D. Replace m′P/A=2D P/Z and α_A=2D+Z′/Z; combine 2P/Z+Z′/Z=2Z′/Z+2νm. This retains all signed full common terms. The 2D² term comes from normalization (also m″/(2m)=D′+2D²), is NOT independent physical dissipation. On growing records with D>0, 2D² and 2νmD and 2(Z′/Z)D are positive costs in this equation, but S_D has no proved upper dominance. Indefinite cross diffusion and centered spectral production cannot be separately assumed negative. 
 For arbitrary reactivations D_+=max(D,0), exact a.e. clamp (derivatives zero a.e on fixed level):
 (Z² D_+)′+2Z² D_+²+2νm Z² D_+=Z² 1_{D>0} S_D.
Integrate whole prefixes retaining actual endpoints. This is a joint signed cumulative feedback identity (no reset of reactivation and no artificial cycle count), but weights Z² can grow without bound and signed S_D upper prefix remains OPEN. One cannot count the square 2D² as an additional part of original D3. The known weighted record result for X=M/M0 remains as proved; no automatic removal of 1/X.

## 2. DOKAZANO: spectral skewness mechanism for variance creation
At nonzero r define m_r=⟨r,Lr⟩/G². Actual spectral probability dπ(k)=|k|²|û(k)|² dk/Z, λ=|k|², mean m=Eπ λ. σ²=Eπ(λ−m)², κ3=Eπ(λ−m)³ (signed). Then G²=Zσ², V=σ²/m and
 m_r−m=κ3/σ².
Because r=(L−m)w in Fourier, this is exact same-spectrum skewness, no heuristic alignment. On nondegenerate r, decompose actual shifted production:
 ⟨r,(L−m)n⟩/A
   =(m_r−m) C_N + ⟨(L−m_r)r,n⟩/A.
 Hence
 V′=2(m_r−m) C_N +2⟨(L−m_r)r,n⟩/A−2ν m_r V−α_A V.
 Positive C_N with positive actual spectral skew contributes positively to V′; opposite sign possible. Remaining signed cross covariance and α_A must stay. Viscous part before normalization −2ν m_r V is nonpositive; after normalization separate exact part −2ν(m_r−B/A)V can have either sign (m_r−B/A=κ3/σ²−V). This is why physical creation of gradients and instantaneous monotonicity of normalized variance are not identical. At r=0 use undivided G² law not m_r or σ divisions; for numerical near-zero report both raw shifted product and norms. No guaranteed loss of χ and no fixed sign for V′ or D′. 

## 3. CORE actual long finite positive histories — exact periodic reference
Sustained adverse behavior can be constructed, not imposed. On 3D periodic cube take mean-zero divergence-free 2D3C velocity with y component a sin x (parameter a≥0) and third component a sin y at t=0. At ν=0, a=1 exact full Euler
 U(t,x,y,z)=(0,sin x,sin(y−t sin x)),
 pressure gradient zero, advection by sin x. Direct volume-mean moments:
 Z_e=1+t²/4, A_e=1+3t²/4+3t⁴/16.
 For y=t², derivative d(A_e/Z_e)/dy=(1/2+3y/8+3y²/64)/(1+y/4)²>0. Thus Z′_e>0 and D_e=(1/2)(log(A_e/Z_e))′>0 for all t>0. This is only an Euler reference; actual positive ν proof follows.
For ν>0 frozen a family U_a(t)=(0,a e^{−νt} sin x,w_a(t,x,y)), w_a solves exact linear advection-diffusion
 ∂t w_a+a e^{−νt} sin x ∂y w_a=νΔw_a, w_a(0)=a sin y.
 Smooth actual NS, independent of z, pressure constant. Differentiate periodic linear parabolic solution in a and spatial derivatives; all finite orders bounded uniformly on fixed a∈[0,1], t∈[0,T], ν fixed. For a=1 compare to Euler w_0 by difference e_t+e^{−νt}sin x e_y−νΔe=(1−e^{−νt})sin x ∂y w_0+νΔw_0, e(0)=0. Standard finite-time Sobolev energy Gronwall with bounded advection derivatives yields ||e||H^s≤C_{s,T}ν, and time derivatives converge in H^{s−2}. On each prescribed finite 0<δ<T, choose small positive ν so actual Z′>0 and D>0 throughout [δ,T] by uniform convergence and strict margins. This is a full unforced NS solution, not a series of prescribed states. Despite a later eventual decay for these particular viscous periodic solutions, no universal finite-time upper limit follows independent of parameters/data. As T→∞ in reference, µ_e=A_e/Z_e∼(3/4)t², cumulative ∫_δ^T D_e=(1/2)log(µ_e(T)/µ_e(δ)) grows without bound across desired finite intervals. For each desired finite amount choose finite T and sufficiently small positive ν. No infinite positive-ν trajectory conclusion.

## 4. CORE and root independent rigorous finite-energy R³ extension
Periodic field is not finite-energy R³; do not identify it with one. Fix δ,T,ν and the strict periodic margins from §3. Choose smooth compact envelope a(y)∈[0,1] equal 1 on core cube, smoothly transitioning to 0 in surrounding thin (relative volume η) shell. Choose η small after T & margins. For frozen parameter a, let periodic mean-zero vector potential A_a=curl(−Δ_per)^−1 U_a, so curl A_a=U_a, smooth all finite derivatives in t,x,a and zero when a=0. Construct compactly supported exact solenoidal approximation
 V_L(t,x)=curl_x [A_{a(x/L)}(t,x)] total curl.
 Equals periodic U_1 on interior, zero outside, and everywhere V_L=U_{a(x/L)}+O(L^-1) in C^m due to slow parameter derivatives. All fixed order C^m norms uniform in L at fixed η,ν,T. Frozen U_a solves SAME ν full NS with pressure constant, so actual defect R_L=∂t V_L+(V_L·∇)V_L−νΔ V_L=O(L^-1) in C^m, supported volume O(L³). Hence ||R_L||W^{m,p}=O(L^{3/p−1})→0 if p>3, ||R_L||H^m=O(L^.5)=o(L^{3/2}). No fake pressure assumption in actual solution; this is actual defect for comparison.
 
Let u_L be genuine local strong R³ solution from V_L(0), compare e=u_L−V_L with full Leray:
 e_t−νΔ e=−𝓟 div(V_L⊗e+e⊗V_L+e⊗e)−𝓟 R_L, e(0)=0.
For integer m large, p>3, W^{m,p} algebra and embedding into W^{m−1,∞}; multiplication by V_L bounded uniformly. Heat derivative estimate and Lp Leray boundedness give mild difference on each finite subinterval length b:
 ||e||_{C W^{m,p}}≤C||e(t0)||W^{m,p}+C_{ν,p,T}√b(||e||+||e||²)+C b||R_L||_{C W^{m,p}}.
Choose fixed sufficiently small b based on coefficient bounds, bootstrap small error, iterate finitely to T (take L large after fixed T). Thus actual e=o(1) in W^{m,p} on [0,T], uniform high sup derivatives by taking m large. Prevents premature local breakdown via usual bounded-coefficient H^s energy estimate; this is perturbative finite-time local existence, no assumed global strong solution.
With uniform derivative sup bounds of V_L,e, mild H^m product estimates yield similarly ||e||_{C H^m}=O(L^.5) using actual residual H^m and fixed finite steps; can use m+1,p bound to control required sup derivatives. Then actual quadratic moments E,Z,A,B and signed cubic P,G_A differ from approximation by O(L²) on [0,T], via Cauchy with H^m and uniform C^m. G_A use transport cancellation and products of gradients and Hessians, no pressure approximation. Divide by core volume ∼L³. Periodic core moments converge to corresponding periodic means (boundary area error O(L²)); transition contribution O(η) uniformly, because all frozen solutions and derivatives bounded. First choose η small relative to strict periodic margins, then L large. Uniform closeness transfers Z′>0, D>0 on [δ,T] and desired large finite ∫D onto actual smooth finite-energy R³ u_L. This is one NS history per initial compact field; not splicing. 
Detailed independent verification archived in dd457dde…; alternative thin relative boundary construction possible. Arbitrary finite T obtained by choosing positive ν small enough and then localization large enough, not a theorem that one fixed viscosity and one fixed initial field can sustain D>0 for all time.

## 5. Genuine cumulative limitation even with prescribed E0,ν,T — but varying u0
Take arbitrary desired K and finite target horizon T_*. First choose finite reference T with µ_e(T)/µ_e(δ) sufficiently large and Z_e(T)/Z_e(0)=1+T²/4 large. Construct actual local R³ flow above, ν small and L large, preserving large cumulative ∫D and global record ratio X=M(T)/M0≥Z(T)/Z0. Initial Q_rec,0=2E0 A0/Z0²≈1+O(η) (equal-shell reference), so Φ0=log_+(Q_rec,0/κ) uniformly bounded by choice of η and L. Exact all-record law implies ∫Ω C_N≥½ log(M/M0)−Φ0/2, hence arbitrarily large finite selected signed contrast as well. For any prescribed E_*>0,ν_*>0 use exact two-param similarity u′(t′,x′)=αu(αβt′,βx′), ν′=ν α/β, E′=E α²/β³. Choose β=(ν_*/ν)² E0/E_*, α=(ν_*/ν)β. Then total initial energy and viscosity exactly E_*,ν_*. All dimensionless contrast integrals, net ∫D and record ratios preserved, time horizon T/(αβ). Since original E0 scales ∼L³, β→∞ and time fits inside ANY prescribed positive finite T_* by increasing L further after other choices. Initial gradients/higher norms vary (and generally become very large); no fixed-data counterexample.
Thus **no finite universal upper bound on this cumulative net or selected contrast depending ONLY on initial energy, viscosity, and horizon over all smooth initial fields**. This is stronger than an abstract scalar clock model: actual smooth unforced finite-energy R³ trajectories constructed. It does NOT disprove a bound C(u0,ν,T_*) depending on the entire fixed initial field, does NOT produce an infinite cumulative contrast in one trajectory, and does NOT prove singularity. User's central goal fixed-data uniform prefix remains OPEN. All old counterexamples preserved. No additional use of original critical D3.

## 6. Numerical work and remaining task
NEMESIS extreme verified history N224 t=.07305 at ν=10^-8 continued previously via N256/N320 and N384 (not different initialization): latest N384 primary .08693 H≈54121.17, spectral tail≈1.02e−7; independent half .08613, wall time not physical stop. Verified original lineage archive 949f1409ec6bf58c8f3305d2b5cd8a695366c326. New next-common N384 paired dt=2e−5/1e−5 and N448 independent spatial lane admitted 51944809417, artifact digest and anchor checks, .0004 interval, strict 5e−5 tail/resource guards. Includes per-step actual m_r, skew, shifted U and V′ from already computed compact tangent, m′=2mD and direct half-log check. No claim N448 passes resource gate until actual output. Do not duplicate early evolution or claim a universal turn. Regular original replay densification 51944571079 streams native covariance inner with all retained q modes; omitted generated n modes orthogonal to retained r for inner exactly, so C_N and directional Rχ computed via K_+²/(A G²) algebra without full F norm at every step; actual full χ measured on prior archived full fields and distinctly labelled native-only where appropriate. Dense discrete M, no certified continuous-time maximum from samples.
 Exact net identities §§1–2 and actual finite adverse families §§3–5 explain why a mere sign assertion about covariance, angle or delayed viscosity cannot settle global regularity. Required remains an actual signed upper prefix for one fixed NS trajectory, with data-dependent constants allowed, not an energy-only estimate; original U_actual_unmatched and ¾D3 reserve retained. This manuscript does not prove that upper bound.