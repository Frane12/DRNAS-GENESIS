
# Nonlinear material feedback: exact second/third source jets and signed delayed gradient law
26 Dec 2026. Full unforced incompressible NS in R³ on any smooth decaying prefix (or periodic smooth flow for numerical diagnostic). This is a continuum identity and a weighted prefix estimate, not the unweighted R_rem closure. 3/4 D3 untouched.

## A. Same material endpoints, true signed gradient storage
D=∂t+u·∇ at one endpoint, D₂=∂t+U·∇x+V·∇y at pair x,y following u. G=∇u, K=∇²p, L=ΔG, a=−∇p+νΔu=Du, j=Da. Define δF=F(x)−F(y); T=δG, Γ=|T|²/2. Full equations:
 DG=−G²−K+νL, −Δp=tr G², DU=a_U, DV=a_V.
 Γ′=P+N+Vd,
 P=−T:δK, N=−T:δ(G²), Vd=νT:δL.
Here colon is Euclidean Frobenius contraction. The pressure term equals −sym(T):tf(δK), since tr T=0. This same identity holds for all material jets of T, K; isotropic contributions vanish from this particular observable, not generally from critical pressure storage or momentum.
Let Gbar=(G_U+G_V)/2, X=sym T, O=skew T, Sbar=sym Gbar. N=−2 tr(Sbar X²)+2 tr(Sbar O²), after internal rotation/deformation exchange cancellation. Keep this identity before all differentiation, not two separately estimated exchange terms. No forced angular motion.

## B. Eulerian and material jets, no pressure model
At a common instant define unnormalised Eulerian time jets u_k=∂t^k u, G_k=∇u_k, p_k=∂t^k p. Full recurrence
 u_(k+1)=νΔu_k−P_Leray Σ_{l=0}^k binom(k,l)(u_l·∇)u_(k−l).
 −Δp_k=Σ_{l=0}^k binom(k,l) tr(G_l G_(k−l)).
On R³ solve with decaying pressure (irrelevant additive constant); on torus set zero mode 0, enforce solenoidality, retain every generated mode. Equivalently Fourier p_k(kvec)=− Σ_{i,j} k_i k_j/|kvec|² * Fourier[Σ_l binom(k,l)u_(l,i)u_(k−l,j)]. Do not replace the nonlocal Hessian by trace or restricted receiving spectrum. A band-limited snapshot with component support ≤K produces u_k support ≤(k+1)K and pressure p_k support ≤(k+2)K; full third material source jets require pressure support through 5K, and independent Γ'''' includes u_4 support through 5K. Use exact sparse convolution or adequately padded FFT and norm/roundoff audit. Jets of the full PDE at a numerical field are not exact jets of an unknown smooth solution unless historical field/particle error is independently bounded.

For any smooth tensor F, along the actual particle:
 DF=F_t+u_i F_i,
 D²F=F_tt+2u_i F_{ti}+a_i F_i+u_i u_j F_{ij},
 D³F=F_ttt+3u_i F_{tti}+3a_i F_{ti}+3u_i u_j F_{tij}
      +j_i F_i+3a_i u_j F_{ij}+u_i u_j u_k F_{ijk}.
Summation in spatial indices. j=−D∇p+νDΔu. These are exact path chain rules; they distinguish Eulerian pressure rearrangement, transport, acceleration and geometric drift without dividing by angle or speed. The recursive alternative for mixed Eulerian/material jets J_(m,k)=∂t^k D^mF is
 J_(m+1,k)=J_(m,k+1)+Σ_l binom(k,l)u_l·∇J_(m,k−l).
Crucial commutator:
 D∂_iF=∂_iDF−(∂_i u_j)∂_jF,
 DΔF=ΔDF−(Δu_j)∂_jF−2(∂_i u_j)∂_{ij}F.
For pressure Poisson, if C(F)=Δu·∇F+2∂_i u_j∂_{ij}F, then
 −Δ Dp = D tr(G²) − C(p)
         = −2tr G³−2tr(G K)+2νtr(G ΔG)−C(p).
This keeps deformation/rotation and pressure transport commutator. For all higher jets differentiate the Eulerian recurrence or use corrected material commutators; never commute D through Δ silently.

## C. All signed second and third derivatives
Write T_m=D₂^m T, A_m=δ(D^m K), B_m=δ(D^m G²), C_m=δ(D^m ΔG). Then exact for source order m≤3
 P^(m)=−Σ_l binom(m,l) T_l:A_(m−l);
 N^(m)=−Σ_l binom(m,l) T_l:B_(m−l);
 Vd^(m)=νΣ_l binom(m,l) T_l:C_(m−l).
The noncommutative products in B_m are B_m=δ[Σ_l binom(m,l) (D^lG)(D^(m−l)G)]. Thus for m=2:
 P''=−(T₂:A₀+2T₁:A₁+T₀:A₂);
 N''=−(T₂:B₀+2T₁:B₁+T₀:B₂);
 Vd''=ν(T₂:C₀+2T₁:C₁+T₀:C₂).
m=3:
 P'''=−(T₃:A₀+3T₂:A₁+3T₁:A₂+T₀:A₃);
 N'''=−(T₃:B₀+3T₂:B₁+3T₁:B₂+T₀:B₃);
 Vd'''=ν(T₃:C₀+3T₂:C₁+3T₁:C₂+T₀:C₃).
Compute A_m explicitly by path formula in B with F=K: separate p_{tt}, p_{ttt}, transport and actual a,j terms. B_m can instead expand the already canceled trace N using multinomial product rules for Sbar,X,O; no reinserted exchange. C_m by same path rule or diffusion commutators above. All cross terms carry actual signs. Independent storage derivatives:
 Γ''=|T₁|²+T₀:T₂,
 Γ'''=3T₁:T₂+T₀:T₃,
 Γ''''=3|T₂|²+4T₁:T₃+T₀:T₄.
They equal P′+N′+Vd′ etc. Check independently, not by defining a residual to vanish. Actual D²Γ or D³Γ is different from derivatives of individual sources. Third source derivatives imply fourth Γ derivative.

## D. Causal law for the production of actual viscous gradients
In endpoint coordinates ∂_{X,i}=∂_{x,i}+∂_{y,i}, Δ_X=Σ∂_{X,i}². Let F=−δ(G²)−δK, L₂=D₂−νΔ_X so L₂T=F; W=ν|∇_X T|²/2≥0. Write
 J_i(T)= (∂_{X,i}U)·∇_x T+(∂_{X,i}V)·∇_y T.
Then
 L₂∂_{X,i}T=∂_{X,i}F−J_i(T),
 L₂W=νΣ_i ∂_{X,i}T:[∂_{X,i}F−J_i(T)]−ν²|∇_X²T|².
This is the actual production of dissipative gradients: pressure and deformation jointly act through ∂F, and transport changes those gradients via J_i. `Vd=νΔ_XΓ−2W` is the exact relation to the signed direct viscosity. A positive or more negative direct viscosity rate at one pair is not equivalent to irreversible dissipation. Direct viscosity derivative also has exact signed form:
 D₂ Vd=ν[(F+νΔ_XT):Δ_XT+T:(Δ_XF+νΔ_X²T−C_X(T))],
 C_X(T)=(Δ_XU)·∇_xT+(Δ_XV)·∇_yT
       +2Σ_i [(∂_{X,i}U)·∇_x∂_{X,i}T+(∂_{X,i}V)·∇_y∂_{X,i}T].
No sign assumption. For smooth actual weight μ(x,y,t)=χ_j(ρ)ρ^-3 θ_j, full weighted production law
 d/dt ∫μ W = ∫μ L₂W+∫(D₂μ+νΔ_Xμ)W,
 and ∫μ Vd=ν∫Γ Δ_Xμ−2∫μ W.
In particular theta-dependent masks have true cross/level flux; cannot replace Δ_Xμ by zero unless μ is purely relative-coordinate dependent. D₂ρ=n·(U−V). This gives exact causal history of creation, genuine loss and spatial redistribution; integrating over time supplies all terminal terms and permits arbitrary refeedings. No positivity of pressure, curvature or lower bound on future dissipative response claimed.

## E. A rigorous uniformly summable normalized signed prefix estimate
This is a distinct derived diagnostic for the actual Γ and its sources, not a second dissipation debit. Use precisely Z=||G||₂², A=||Δu||₂², M=max_{s≤t}Z(s), a_clock=A/M² on nonzero solution (M(0)>0). Existing finite clocks ∫Z≤E0/ν, ∫a_clock finite. Take a FIXED nonnegative smooth relative annulus μ_j(z)=χ_j(|z|)|z|⁻³, with bounded kernel mass and |∇μ_j|≤C r_j⁻4 supported at radius ~r_j (dyadic). Define Γ_j=∫∫ μ_j Γ, P_j,N_j same for P,N, L_j=∫∫ μ_j|∇_X T|², B_j=∫∫(δu·∇_z μ_j)Γ, z=x−y. No evolving owner in this sub-identity; mask approximation is NOT presumed. Integrate exact material derivative:
 Γ_j′=P_j+N_j−ν L_j+B_j.
Because μ_j depends only on separation, Δ_Xμ_j=0. Translation invariance gives Γ_j≤C Z and L_j≤C A. At fixed z use translation and Cauchy/Hölder:
 ∫|δu| Γ dx ≤ C||δu||₃||δG||₃²≤C r_j||G||₃³≤C r_j(ZA)^(3/4).
Integrating annular kernel derivative yields |B_j|≤C(ZA)^(3/4). All constants independent r_j.
Now divide by M². Absolutely continuous record M on any smooth prefix is nondecreasing. Exact identity
 ∫₀ᵗ(P_j+N_j)/M²
 = Γ_j(t)/M(t)²−Γ_j(0)/M(0)²
   +ν∫₀ᵗ L_j/M²−∫₀ᵗ B_j/M²+2∫₀ᵗ Γ_j dM/M³.
Bounds:
 Γ_j/M²≤C/Z0; ∫ L_j/M²≤C∫a_clock;
 ∫Γ_j dM/M³≤C∫dM/M²≤C/Z0;
 |B_j|/M²≤ C Z^(3/4) a_clock^(3/4) M^−1/2
             ≤ C Z^(1/4) a_clock^(3/4).
The last time integral ≤C(∫Z)^(1/4)(∫a_clock)^(3/4) by Hölder. Hence two-sided uniform signed prefix bound independently of shell radius and reactivation count. For fixed nonnegative geometric shell weights η_j=2^−εj on j≥0, ε>0, sum all estimates with factor (1−2^−ε)^−1, no dependence on finest cutoff, no hidden record or pressure sign assumption. This is a genuine bounded weighted pressure/deformation action with actual relative-gradient viscosity and material transfer (no need to bound P,N separately). No D3 consumed. It controls the normalized signed diagnostic, not the actual unweighted critical Hessian/pressure residual. Cannot remove M⁻² or geometric weights by monotone convergence with uniform constants as ε→0. In particular source-owner dependent μ introduces D₂θ, Δ_Xθ; those are not bounded by this fixed-annulus proof. And Γ is gradient storage, not original coercive S_net; no stock transfer to R_rem without matching all exact original coefficients/owners.

## F. Prediction protocol and interpretation
At each genuinely unseen initial field compute f=P,N,Vd and f',f'',f''' from full jets; compare Taylor polynomials f0+f1 t, plus f2 t²/2, plus f3 t³/6, using a fixed first transversely sign-changing polynomial root and predeclared forecast interval, not a fit to seed02 or seed04. Degeneracy, zero crossing absent, or root outside accepted horizon must abstain or be censored explicitly; polynomial root is not a certified continuum event without true remainder and propagating historical error. Re-evaluate the exact physical jets at stored initial and terminal fields and targeted recovered interior states with hashes matching original traces. Do not equate finite-difference curvature from scalar traces with exact jets of the full PDE. 
Independent integer checks: 2048 matrix-product/multinomial contractions and 1024 polynomial material path chain identities. These are algebra checks only, not a PDE stability proof. The actual unweighted R_rem, including unmatched scalar/helical and other pressure/geometry, remains open. The prior 3/4 D3 and all retained Q/P_H unaffected.
