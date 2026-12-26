# Joint scalar–Hessian high-storage Gronwall sector
26 Dec 2026. **Closed genuine source selection on a dynamically selected time set, not universal regularity.** Continues b6ebf49f… and CORE 9cbb22ad… . This verifies the actual multiplier hypotheses left conditional in the previous note and explicitly pays a joint sector, without moving any stock or D3. Use original S=S_net≥Y and original signed residual bJ_other+V_mixed,fresh+U_actual_unmatched. All previous angular, memory, pressure and viscosity allocations preserved.

## 1. Uniform per-receiver operator bounds from the original kernel (DOKAZANO)
The actual reconstructed receiver in ANCHORED-JOINT-RADIAL-FILTERED-TRANSPORT-CLOSURE.md (e20ee101…) is
 T_mid,j=ζ_j(m_j I−K_j*)(Π_{K_new}−Π_{Λ_j}), K_j=χ_jρ^−3≥0 even, m_j=∫K_j≤C fixed; Π_K smooth even radial Fourier lowpass with fixed Schwartz convolution profile π_K(y)=K³π(Ky). Exterior selector ζ_j=1−θ_j is scalar in time for each shell (not a pairwise local mask). K_new≥Λ_j>0 with actual adaptive caps. For any 1≤p≤∞,
 ||m_j I−K_j*||_{p→p}≤m_j+||K_j||₁=2m_j,
 ||Π_{K_new}−Π_Λ||_{p→p}≤2||π||₁,
 ||T_mid,j||_{p→p}≤4m_j||π||₁ |ζ_j|.
Uniform independent of both actual frequency thresholds, reactivations and shell scale; time derivative of T_mid already belongs to original real B_move. This establishes p=3 and p=3/2 without requiring any new hypothesis. Does not extend to an arbitrary spatial owner multiplication inside the Fourier operator; here this is precisely the reconstructed full receiver used before the exact P_old subtraction. ζ_j zero on sufficiently small shells for each smooth prefix, outer radius fixed. Define n_s(t)=1+#active receiving shells, finite for each smooth t; no uniform bound up to T* is assumed. The actual cumulative sum norm ≤C n_s. 
 For original full scalar projected joint block
 J_mid=Σ⟨Dh(u)T_mid,j u+T_mid,j h,Leray(u×ω)⟩.
 Holder exponents 3/2,3 and above bounds:
 ||Dh(u)T_mid,j u+T_mid,j h||_{3/2}≤ C||u||₃²≤C Y^{2/3}
 since ||Dh(u)||op≤2|u|, h=|u|u. Bounded L³ Leray (standard Riesz transform) and Sobolev u,ω L⁶ yields ||Leray(u×ω)||₃≤C||u||₆||ω||₆≤C√(ZA). Hence
 |J_mid|≤C_s n_s S^{2/3}√(ZA).
This is after the exact scalar projected pressure/transport grouping, not a pressure-only bound. Existing J_mid=J_paid+J_other and J_paid has proven absolute cost. No use of F_lo terminal or altered scalar viscosity.

## 2. Actual fresh Hessian on whole still-available owner (DOKAZANO)
At fixed endpoints U,V and fixed n, d=U−V, w=(|U|+|V|)/2≥|d|/2. Full half-net 6x6 Hessian Hnet=BᵀAB+BᵀXm+mᵀMm as given in ANCHORED-EXACT-NET-HESSIAN-ALIGNED-SOLENOIDAL-RECOVERY.md. In its notation positive mean matrix S_h=sym(K(Dh_U+Dh_V)/2)≥c w I from original full-h cone bound, D=K(Dh_U−Dh_V), E_U and E_V from D²h contractions with Kd, A=S_h+(E_U−E_V)/4, X=D+E_U+E_V, M=E_U−E_V−DᵀS_h⁻¹D/4. Because Dh globally Lipschitz (bounded D²h away from zero, continuous Dh), ||D||≤C|d|. Also ||E_U||+||E_V||≤C|d| and ||DᵀS_h⁻¹D||≤C|d|²/w≤2C|d|. Thus matrix is diag(S_h,0) plus symmetric perturbation of norm ≤C|d|. Negative eigenvalues have magnitude at most C|d|, so on actual z_i=(B_i,m_i), N_H≤C|d|Σ|z_i|²≤C|d|g, g=|G_U|²+|G_V|². At w=0 original numerator zero; use regularized limit/no division by w at zero. This argument retains exact full signed Hnet=P_H−N_H and negative spectral part not scalar clip.
 Let θ be **only** fresh matching owner after all previous allocations, optionally after expanded amplitude selections in b6ebf49f. Let n_v=1+#remaining annuli on Rν<r_j<Rfar. Since actual retained F0≥c Σ∫K_j w|d|² and w≥|d|/2,
 Σ∫θ K_j |d|³≤C S.
Also by translation invariance and θ≤1,
 Σ∫θ K_j g^{3/2}≤C n_v||∇u||₃³≤C n_v Z^{3/4} A^{3/4}.
Hölder on joint weighted measure across all these shells gives, for actual signed fresh source (after summation)
 V_fresh=−(νc0/3)Σ∫θ K_j(P_H−N_H)
 ≤C_v ν S^{1/3} n_v^{2/3} √(ZA).
Do not separately pay N_H and still spend P_H on this same fresh share as if whole net unknown. Estimate the net from above; Q/2 and previous positive reservations retained. If the estimate is not used on a time slice, keep whole signed net for possible actual opposing compensation with other sources.

## 3. New joint dynamic gate (DOKAZANO on its actual support)
Let G_clock=Z+a, S>0 on nonzero solution. Define the source-only measurable time selector
 χ_G(t)=1 iff 
 |b| C_s n_s √(ZA) ≤ (1/2) G_clock S^{1/3},
 ν C_v n_v^{2/3} √(ZA) ≤ (1/2) G_clock S^{2/3};
 otherwise χ_G=0.
One can equivalently select larger joint gate whenever sum |b|C_s n_s S^{2/3}√ZA + ν C_v n_v^{2/3}S^{1/3}√ZA ≤G_clock S. This latter gate is preferred if testing both available bounds together. Fixed constants are those of §§1,2. Then on χ_G=1
 bJ_mid+V_fresh ≤ G_clock S.
 Since J_mid=J_paid+J_other exactly, restore bJ_paid from the original known contributions ONCE on χ_G, and replace bJ_other+bJ_paid by bJ_mid; on complement retain original known J_paid. Its whole signed prefix was controlled by absolute action, so restricted old known J_paid remains bounded. No other old bounded primitive is restricted by this maneuver. Equivalently retain original B_known but include correction −χ_G bJ_paid with its known absolute cost; not a new physical dissipation. On chosen time slices retain same S, same ¾D3, unused Q and established I_transfer. Mask only SOURCES, no derivative of χ_G and no fake flux. No assumption on future S or a reversal.
 Integrate selected joint contribution ≤∫G_clock S. As in previous note, this is a legitimate Gronwall term because ∫G_clock≤C(E0,Z0,ν). All earlier proved positive fractions remain untouched. Can also use one of the two inequalities on a fresh component separately if other fails, but never count same selection twice.

## 4. Smallest explicitly updated remaining source (OTVORENO)
Preferred updated original master:
 S′+¾D3+Q_unused,new+I_transfer ≤ (C0+C_G G_clock)S + B_known,new 
     +(1−χ_G)(bJ_other+V_fresh)+U_actual_unmatched.
Here V_fresh already restricted to the expanded amplitude complement if that source estimate used at preceding step. The new C_G includes previous Gronwall-compatible allocation and joint gate. In B_known,new put the finite C∫(Z+a) additive term and the old J_paid restricted as above; do not add a new debit for the same J_paid. U_actual_unmatched stays actual original pressure/geometry/old partial shares with full signs. The gate may fail on arbitrarily many intervals; no automatic coverage or uniform upper bound for the displayed remaining joint signed source. The previously demonstrated scalar clock-consistency obstruction (CORE 9cbb22ad…) also explains why large threshold time slices are not automatically all times. No claimed divergence of actual trajectories.
 The weak prefix criterion remains sufficient: if upper primitive of remaining signed sum bounded by C+∫g_new S with integrable g_new, same Gronwall and H¹ continuation proof. No alternate unproved assumption replaces original gap. Full-source common storage and viscosity cannot be erased by subtracting F_lo; pressure history/owner interface exact identities stay. 
Status: NEW rigorously controlled actual joint time sector, no D3 debit, no uniform global regularity proof.