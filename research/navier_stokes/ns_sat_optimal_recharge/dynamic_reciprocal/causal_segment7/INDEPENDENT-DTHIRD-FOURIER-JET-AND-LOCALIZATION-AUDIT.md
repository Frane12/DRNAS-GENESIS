# Independent full Fourier temporal jet and D''' sign certificate

26 Dec 2026. **Exact rational local periodic 3D NS derivative, not a global regularity result.** D=(log(A/Z³))′. Reconstructs through order four directly from complete Fourier jet, independently of CORE's moment-derivative code at 64689cd36619ba4e1a06f5e41c160ad80463eda0; pressure vanishes identically for this exact invariant 2D3C family, not assumed zero for generic 3D fields.

## 1. Complete periodic field and all generated time-jet modes

On volume-normalized (2π)^3 torus use actual full unforced NS
  u=(0,a(t)sin x,w(x,y,t)), a(t)=exp(−νt),
  w_t+a(t)sin x w_y=νΔw, w(0)=sin y−e sin x cos y+h cos 2x sin y, h=1/4.
This is solenoidal (no z dependence), constant pressure, and true local/genuine smooth trajectory. Let imaginary Fourier amplitudes ŵ(j,l)=i b(j,l), l=±1; all other l vanish under this exact passive-scalar dynamics. At t=0:
  b(0,l)=−l/2,
  b(j,l)=j e/4 for |j|=1,
  b(j,l)=−l h/4 for |j|=2.
Use both signs l=±1, not a single real-part normalization approximation.

By full Fourier convolution (shear contributes k=(±1,0,0)), at t=0 exact derivatives b_n=∂_t^n b obey
  b_{n+1}(j,l)=−ν(j²+l²)b_n(j,l)
     −(l/2) Σ_{a=0}^n binom(n,a)(−ν)^a[b_{n−a}(j−1,l)−b_{n−a}(j+1,l)].
At order n the support lies in |j|≤2+n. Our exact maps through n=4 retain all 10,14,18,22,26 possible scalar Fourier indices respectively (including any zero coefficients in those maps), no filtering or projection loss. The actual field also has its analytic shear modes. Any mode beyond these ranges has zero derivative at the specified order by the recurrence, not a spectral approximation.

For s=0,1,2,3 (moments U,Z,A,B respectively), exact complete jet:
  M_s^(n)= (1/2)(−2ν)^n + Σ_{a=0}^n binom(n,a) Σ_{j,l}(j²+l²)^s b_a(j,l)b_{n−a}(j,l).
This follows differentiation of the squared real amplitudes and the shear energy. P,G_A from pairing the actual nonlinear b-jet with b0 weighted by λ or λ². Calibrate ν(e)=[G_A/A−3P/Z]/[B/A−3A/Z] so D=0 exactly pointwise for each e (not interval equality of decorrelated quantities). The log fourth derivative formula is
  (log f)'''' = f''''/f−4f'f'''/f²−3(f'')²/f²+12(f')² f''/f³−6(f')⁴/f⁴.
Consequently D'''=(log A)''''−3(log Z)''''. This is evaluated from moment jets directly, not differentiating CORE's source expression or only the resolved nonlinear modes.

## 2. Exact interval results, independent tighter enclosure

Original rational root bracket
  e_- = 82555817/67108864,
  e_+ = 41277909/33554432.
At rational endpoints with exact ν(e) and h=1/4:
  D=0 exactly;
  D′(e_-) ∈ [−0.000000004842121, −0.000000004842120],
  D′(e_+) ∈ [+0.000000004830164, +0.000000004830165].
Enclosures outward exact decimal conversion from rational endpoints. Exact opposite D′ signs, ν>0 and increasing Z,A throughout bracket; continuity proves at least one root D=D′=0. No claim uniqueness of parameter root.

Natural interval on entire bracket gives
  ν∈[0.035592801730,0.035592820480],
  D″∈[0.074963646643,0.074971244261],
  D'''∈[0.095145969316,0.095188154932].
Divide bracket into four equal rational subbrackets (exact entire cover, no discarded undecided points) and take hull. Gives improved:
  **D″∈[0.074966494386,0.074968396518]**,
  **D'''∈[0.095161779169,0.095172345080]**.
The latter is strictly contained within CORE target [0.09515427,0.09517985]. All inequalities verified by rational comparisons (not by floating preview); 26 exact independent assertions passed, including U′ and Z′,A′ moment law checks at both actual calibrated endpoints. Script e56067a3c551a25b429cdc3fc085fd19e099b0e0 verify_independent_Dthird_fourier_jet.cjs. This is local full PDE temporal jet arithmetic, not sampled signs or imposed preokret.

At actual periodic algebraic root, D(0)=D′(0)=0, D″(0)>0 and D'''(0)>0. Smoothness implies D(t)>0 for short positive time, initially D(t)=D″(0)t²/2+O(t³), not a universal sign for all data/horizons. Both temporal derivatives positive and no forced eventual turn claimed.

## 3. Strict sign transfer to compact R³ data only (periodic numerical intervals not transplanted)

Previous actual amplitude-family curl localization method dd457dde17d… (immutable prefix dd457dde): for each (e,ν) in compact neighborhood of original bracket, exact smooth periodic U_a(t,x) with initial amplitude a times above data, 0≤a≤1. Its shear is a e^(-νt)sin x; passive scalar solves same linear transport-diffusion with that shear and initial a w(0). For bounded small time and fixed finite space/time/a parameter derivative orders, all periodic derivatives uniformly bounded (fixed finite-order linear differentiated equations). Pressure is constant in every frozen periodic field.

Let smooth amplitude envelope a_L equal 1 on cube of scale L, zero outside including transition width L^γ, 0<γ<1; derivatives of positive order O(L^-γ), transition volume O(L^(2+γ)). Define V_L(t,x)=curl_x[curl L_per^(-1) U_{a_L(x)}(t,x)] (outer total spatial derivative). Periodic vector potential valid mean-zero. V_L exactly equals U_1 in core, compactly supported smooth solenoidal; all fixed mixed derivatives uniformly bounded. Actual unprojected residual r_L=∂t V_L+(V_L·∇)V_L−νΔV_L occurs only on transition and is O(L^-γ) in any fixed finite spatial and temporal derivative norm pointwise, because frozen U_a solves full NS with constant pressure. Consequently each fixed ∂_t^k r_L has H^s norm O(L^(1−γ/2))=o(L^(3/2)), W^{s,p} norm O(L^((2+γ)/p−γ))=o(1) for p>(2+γ)/γ. All constants uniform over compact parameter rectangle.

For actual unforced whole-space NS u_L starting from V_L(0), subtract the exact differentiated projected equations at 0. For finite order n≤4, induction via
  ∂_t^(n+1)u_L = νΔ∂_t^n u_L − 𝓟 Σ_{a=0}^n binom(n,a) (∂_t^a u_L·∇)∂_t^(n−a)u_L
and projected residual for V_L gives jet errors in H^s=o(L^(3/2)), W^{s,p}=o(1) at needed finite derivative orders. Justification: pick enough initial derivative order to afford two spatial derivatives per step; Leray bounded in L² and L^p, V_L derivatives uniformly bounded; W^{m,p} with p>3 controls needed lower derivatives in L∞ for products of errors, so each product with one error inherits its small H^s or W^{s,p} bound. Start zero error at n=0. This proves derivative convergence including full nonlocal projection, not constant pressure imposed on compact field. Local smooth existence for compact datum suffices; no uniform future higher norm bound. Normalize integrated moment derivatives by core volume L³: jet difference o(L^3) by H^s Cauchy, transition o(L³), periodic core average converges to volume mean. This gives uniform convergence of all finite normalized moment jets through order four, hence log-derivative ratios wherever Z,A bounded away from zero relative core volume.

Retune ν_L(e) using actual localized initial P_L,G_A,L,Z_L,A_L,B_L by same affine-in-ν D=0 formula. Denominator nonzero uniformly for large L by strict periodic bracket, ν_L(e)→ν_per(e)>0 uniformly. Then exact D′ at two rational e endpoints has opposite signs for sufficiently large L (small but strict periodic margins); IVT selects actual e_L with D=D′=0. Strict positive Z′, A′, D″, D''' transfer uniformly by jet convergence. This constructs real compact finite-energy R³ initial fields with true local double-repair D=0,D′=0 and D″>0,D'''>0. The value 0.095… quotients is a certified **periodic** enclosure only; no explicit localization size L or finite R³ interval computed, and no claim that corresponding R³ digits coincide. Pressure projections in derivative induction retained exactly, not ignored.

No actual solution with indefinite positive net input or finite-time singularity constructed. No global proof from these feedback derivatives. Full J_E/A and physical ¾D3 remain untouched.
