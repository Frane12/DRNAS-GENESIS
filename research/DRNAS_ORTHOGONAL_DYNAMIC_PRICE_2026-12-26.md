# Dynamic realizability and orthogonal polynomial transfer — exact signed geometry and weighted price
26 Dec 2026. One full NS history, actual moments E,Z,A,B,C4=||L²u||²; L=−Δ, N=−𝓟(u·∇u), P=⟨N,Lu⟩, G_A=⟨N,L²u⟩, G_B=⟨N,L³u⟩. c=Z/(2E),m=A/Z,Δ=m−c,V=B/A−m,D=C_N−νV, C_N=G_A/A−P/Z. S below denotes ortho source ⟨N,R⟩, NOT original critical stock S_net. No new D3 reserve. All exact identities on smooth prefixes; finite-dimensional tests not global regularity.

## 1. DOKAZANO: moment polynomial and Gram degeneracy
Find R=(L²−ℓL+π)u orthogonal to u,Lu in actual L²:
 A−ℓZ+2Eπ=0, B−ℓA+πZ=0.
 Gram determinant 2EA−Z²=2E ZΔ≥0, strict positive for nonzero R³ L² (equality sphere support impossible). Solutions
 ℓ=(2EB−ZA)/(2EA−Z²)=m(1+V/Δ),
 π=(ZB−A²)/(2EA−Z²)=c m V/Δ=c(ℓ−m).
 Roots real positive (ℓ²−4π=(ℓ−2c)²+4cΔ>0). At exact periodic monochromatic Δ=0, Lu=m u,A=m Z,B=m²Z, N energy cancellation implies P=G_A=0, R=0 for any polynomial with root m, coefficients not unique; no quotient derivative asserted there. Near Δ→0 retain raw Gram equations. Projection identity
 L²u=R+ℓ q_E+(ℓc−π)u, q_E=(L−c)u, R⊥u,q_E.
 Thus ||R||≤||L²u|| (C4), ℓ||q_E||≤||L²u||, |ℓP|≤||N||||L²u||, uniform in Gram denominator but C4 not controlled by previous clocks. ||R||²=C4−ℓB+πA. No assumption small R near degeneracy.
 
## 2. DOKAZANO: full coefficient evolution, time differentiation and shared energy feedback
R_t=(L²−ℓL+π)N−νLR−ℓ′ Lu+π′u.
 Exact norm identity ½(||R||²)′=⟨R,(L²−ℓL+π)N⟩−ν||∇R||², coefficient derivatives cancel by actual orthogonality. Not independent new D3 budget.
 Differentiate two constraints:
 ℓ′Z−2Eπ′=2S,
 ℓ′A−π′Z=2 S1−2ν||R||², S1=⟨N,LR⟩.
 Hence (ZΔ)ℓ′=2⟨(L−c)N,R⟩−2ν||R||², π′=cℓ′−S/E.
 These retain shared full Leray nonlinearity. Raw Gram equations valid without division; no uniform bound on ℓ′ when Δ→0. Also exact S′=⟨N_t,R⟩+⟨N,(L²−ℓL+π)N⟩−νS1−ℓ′P, π′ term cancels (⟨N,u⟩=0). N_t=−𝓟(u_t·∇u+u·∇u_t), full pressure and generated modes.
 
 Actual basic + ortho transfer:
 G_A=ℓ P+S, G_B=ℓ G_A−πP+S1, A′−ℓZ′=2S+2νπZ,
 S/A=C_N−(V/Δ)P/Z, **D=(V/Δ)(P/Z−νΔ)+S/A**.
 S⊥q_E so |S|≤||R||√(||N||²−P²/(ZΔ)). This is real directional limitation, no uniform C4 bound. 
 Since W_E=||q_E||²=ZΔ=Aδ, δ=Δ/m, J_E=(ℓ−c) W_E=AV+ZΔ², energy-centered evolution exact:
 W_E′=2S+2(ℓ−2c)P−2νJ_E;
 (L−c)q_E=R+(ℓ−2c)q_E+cΔ u,
 L q_E=R+(ℓ−c)q_E+cΔ u, all three components orthogonal.
 Combine coefficient derivative with W_E:
 **½ J_E′+ν||R||²+ν(ℓ−c)J_E
 =⟨(L−c)N,R⟩+(ℓ−c)S+(ℓ−c)(ℓ−2c)P−½c′W_E.**
This is equivalent to direct q_E gradient law with ||Lq_E||²=||R||²+(ℓ−c)²W_E+c²Δ²(2E). Remaining center pairing cΔP−ν c ZΔ²−c′W_E=−½c′W_E exactly. The positive R-square cost is part of SAME actual centered gradient evolution, never new debit. 
 Let Q_cost=V+Δ=B/A−c=δℓ. Then 
 **Q_cost′+2ν||R||²/A=ℓ δ′+2⟨(L−c)N,R⟩/A
                      =2(cV/Δ)D−c′+2 S1/A.**
Second follows direct G_B and C4 identities and α_A=2D+Z′/Z, no missing ℓ′. This is dynamic price of existing joint cost, not a substitute scalar assumed small. Integrating with 1/X retains actual Q_cost/X endpoints and ∫Q_cost dX/X²; right higher source not bounded by old clocks. Do not count R² viscosity on top of existing common physical J_E/A.

## 3. DOKAZANO: signed triad factor and degenerate cancellation
For full Fourier transform appropriate real/conjugate convention k=p+q:
 T(k,p,q)=Re[-i (û_p·q)(overline{û_k}·û_q)] with common convolution normalization included. Receiver Leray projection drops in inner product with solenoidal û_k. Incompressibility and reality yield T(q,−p,k)=−T(k,p,q). Therefore
 S=½∫(P2(λ_k)−P2(λ_q)) T(k,p,q)
  =½∫(λ_k−λ_q)(λ_k+λ_q−ℓ) T(k,p,q), P2(λ)=λ²−ℓλ+π.
Complete signed Fourier triads before absolute values; π cancels by energy antisymmetry exactly. Equal-radius exchange or receiver/partner λsum=ℓ cancels, including exact two-shell support. Norm production ⟨R,P2 N⟩ same transfer weighted P2², difference equals above factor times P2_k+P2_q. Full helical polarizations may be resolved inside each transfer without dropping phases or pressure; no extra universal helical sign. No one-way cascade. Generic broad triad can be positive or negative. 
 Periodic lattice cannot maintain a continuous genuinely moving two-shell support on connected smooth time interval: nonzero coefficients persist locally, if at most two nonzero occupied radii and both positive then pair locally constant; time analyticity further prevents switching a nonidentically active third radius only at isolated times. R³ exact nonzero L² support on finite spheres impossible. Scalar four-moment data do not impose two-shell support.

## 4. DOKAZANO: temporal differential and actual weighted residual sectors
R⊥Lu, hence **S=⟨u_t,R⟩=½A′−½ℓZ′+πE′** exact. Orthogonal moment A−ℓZ+2Eπ=0 gives S=½ℓ′Z−π′E; cannot freeze ℓ or π. Divide by A and substitute:
 S/A=½(log(m/m0))′−(V/(2Δ))(log(c/c0))′.
 With X=M/M0 on full time interval:
 ∫ S/(A X)=½[log(m/m0)/X]_0^t+½∫log(m/m0)dX/X²−½∫ (V/Δ) dlog c /X.
This is the actual geometric transfer of moving spectral basis, not an arbitrary extra error. On time subsets include their genuine entry/exit terms (or use smooth clamp primitive when it applies). No proof that signed ratio derivative or endpoint terms finite unweighted. 
 On Ω_J∩{P≥0}, ℓ≥0 ⇒ (S/A)_+≤(G_A/A)_+; actual growing records all included, positive weighted ortho cost finite by whole-source weighted bound e71cf4…. On Ω_J∩{V/Δ≤b}, |S/A|/X ≤ |G_A/A|/X+(1+b)|P/Z|/X, finite by prior joint weighted G_A and pointwise |P/Z|≤ενΔ+clock. Another actual weighted gate δ√H≥β z uses (V/Δ)|P/Z| ≤ν V K H^-1/4√z/√δ ≤(K/√β)ν V, with previous common weighted V bound. All actual record times with H≥H_min selected by δ≥√H/K². Union via disjoint source sectors, no repeated debit.
 Entire Ω_J has uniformly finite weighted ABS scaled residual: m S/(ℓ A)=(m/ℓ)G_A/A−P/Z, m/ℓ∈(0,1]. This does NOT establish finite full signed/absolute residual on P<0, V/Δ→∞ regime; full source joint already controlled, cannot split and pretend cancellation unnecessary. 
 New narrow weighted R² cost on actual time sector ℓ′≥0, ||(L−c)N||≤L_* m||N||: Gram law + Young give ν||R||²/(A m)≤|| (L−c)N||²/(ν A m)≤L_*²||N||²/(ν Z)≤L_*² K² √ZA/ν. Weighted by 1/X finite from M0∫√Za. Only actual matching sector, no extra D3; derivative gate open elsewhere and no unweighted inference. 

## 5. Dynamic realizability of original scalar model
If scalar Z=M=z→∞,A=h0 z³,B=(1+v)A²/Z,E remains positive and bounded, v constant>0, m~z²,c~z,δ→1, ℓ~(1+v)m, π~const z³. Exact two-shell model R=0 requires (3m−ℓ)Z′=2νπZ. For v≥2 coefficient nonpositive (strict for v=2 due γ>0), impossible active growth. For 0<v<2 exact requirement Z′=O(Z²); inconsistent with chosen z′~z^{1+1/α},1/2<α<1, and generally ∫Z finite forbids divergent log Z under Z′≤C Z². This is rigorous two-shell model obstruction, not all broader spectra.
 Actual broader distribution must supply S=[(3m−ℓ)Z′−2νπZ]/2. For v≠2, magnitude ≳z^{3+1/α}; ||N||≤K h0^.25 z^{3/2} so ||R||²≳z^{3+2/α}. For v=2 required negative residual magnitude ≳z⁴, norm²≳z⁵. No known C4 upper excludes these; parabolic C4 scaling z⁷ exceeds power for α>.5. Exact instantaneous E,Z,A,B of positive moment data can be realized by smooth real solenoidal R³ Fourier annular bumps (thicken two positive atoms and tune radii/masses by confluent Vandermonde IFT), choosing generic angular cones with no triad return gives P=G_A=0, which demonstrates energy moments DON'T prescribe nonlinearity. Other localized active-scale fields have fixed E,ν, Z∼λ,A∼λ³,B∼λ⁵,P∼λ³P_v>νA,G_A∼λ⁵G_Av, D∼λ²D_v>0, H constant,v constant,δ→1 by high parabolic packet + disjoint low reservoir, local nonlinear integrals additive after pressure pairing cancellation. Varying data, not actual infinite history. CORE also tuned disjoint packets via IFT to exact initial A′=3m Z′>0 at fixed ν, without proving persistence or higher moments. Independent audits bd70b4d… and a6291804…. No mathematical proof exact scalar broad-spectrum path impossible; constraints now explicit signed R.

## 6. Actual adverse wide-spectrum fields (and correction)
CORE three occupied shell periodic 2D3C u=(0,sin x,sin y−ε sin x cos y+η cos2x sin y), ε=2,η=1/10,ν=.01. λ=1,2,5, Fourier L² volume mean weights1,1,1/400, nonlinear signed T=(-1/2,19/40,1/40). Full generated λ10 retained in N; absent initially in u pairing, pressure gradient zero for this particular periodic field. E1.00125,Z3.0125,A5.0625,B9.3125,C4=18.5625, ℓ=1359/425,π=970/425,P2(λ)=(36,−48,4800)/425. S=396/2125>0, ||R||²=144/425. **Corrected exact ||∇R||²=293904/180625≈1.627150173 (not 1152/425)**. Nonlinear production ⟨R,P2N⟩=23057856/(40·425²)≈3.191398754, so half norm-square derivative≈3.175127253 positive. Correction archive 74f2cc8e…; strict signs unchanged. D≈.2075385 positive and Z′>0. Compact smooth R³ localization preserves strict signs on a short actual interval, not infinite.
 Other ε=1,η=1/20,ν=.001 actual witness in 898a772… has S=321/8365>0,D=2002856/7756125>0, Z′=17071/32000>0, both actual physical channel derivatives positive, S′ and D′ positive. Thus even both growing viscosity channels do not force immediate decline. Further actual finite interval examples: periodic Euler mixing reference x=t², Z=1+x/4,A=1+3x/4+3x²/16,B=1+7x/4+3x²/2+5x³/32,E=.5. Exact S=t x(5x−24)/(32(2+x))>0 for t>√(24/5), AV=[x/2+x²+x³/4+x⁴/256]/(1+x/4), ZΔ²=(x/4+x²/8)²/(1+x/4), both increasing, D>0,Z′>0. Full positive-ν passive-scalar NS approximates reference on any chosen finite [3,T]; earlier rigorous compact modulation extends to actual R³ finite histories. ∫S/A~(5/6)logT grows across finite families. Exact NS similarity α,β fixes prescribed E,ν and compresses interval into fixed finite horizon, both weighted (with X invariant) and unweighted S/A time integrals invariant along each similarity. Large unweighted cumulative across different data disproves energy-only unweighted bound, NOT proved weighted data-dependent bound. In reference X∼t², tail weighted S/A∼t^-3 integrable. Never same fixed-data infinite divergence.

## 7. Actual NEMESIS contrast and remaining weighted problem
N384 primary .08595→.08635 all21 accepted samples negative S! 3 matched stored fields independently compute C4, R norm, S, max S error7.45e−9. Weighted sampled common Ω_J integrals S/(AX)=−.0007006553264, ℓP/(AX)=+.0046609603938, total G_A/(AX)=+.0039603050674, identity gap4.34e−19. Sampled Q_J gate only; no true continuum history certification. D split at start S/A−5.97762364 plus common+28.35649005→D+22.37886641, end−6.00452034 plus+28.38440999→+22.37988965. Both gradient cost derivatives positive throughout. Thus this actual residual opposes feed while common base dominates. Previous broad adverse witnesses demonstrate no universal sign. Historical direct audits of actual selected checkpoints 51950676109 and archive5a9d4d5…, no interpolation. 
 Unweighted required actual common source ∫Ω G_A/A or selected ortho criterion remains OPEN. All old weighted upper costs preserved, no monotonicity assumed, no additional ¾D3 debit. Independent CORE audits bd70b4d…, a6291804…, 9b6b5e52…, 74f2cc8e…, 898a772… confirmed component identities and corrected arithmetic.

Historical N384 audit (79cf1010beeb3f58d3abd0b9c5605894a6633f4f): 7 unique actual .08385–.08565 fields, all S<0, both JE channel derivatives positive; S/A −5.84113→−5.95762; common +28.20779→28.33546; net +22.36667→22.37783. Sparse nine times through .08635 weighted S integral −.00443378238, common +.02118818789, total +.01675440551. Not certified quadrature or full continuous history.