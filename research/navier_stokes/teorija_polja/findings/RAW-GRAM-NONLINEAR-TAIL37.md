# RAW-GRAM-NONLINEAR-TAIL37 — exact transport commutators and nonlinear high-output tails

14.12.2026. Targeted continuation of GRAM-MOVING-CLOCK36 and GRAM-SIGNED-CLOCK35, with UV34/GRAM33/GRAM32/GRAM31 and their inherited first-hit hypotheses unchanged. Smooth solenoidal unforced NS on R³, ν>0, sufficient regularity and decay on compact smooth prefixes, physical L² and unitary Fourier. Normalized periodic Fourier–Galerkin tests separate. No claim of bibliographic novelty. R³ OPEN.

## 1. Exact split of the actual nonlinear direction

Write B(a,b)=−Π[(a·∇)b], N(u)=B(u,u), l=P_{r≤d}u, v=u−l, with d>0 fixed. Define T_l a=B(l,a), D_l=B(v,l), H=N(v). Then N(u)=T_l u+D_l+H exactly. T_l is skew-adjoint in the real solenoidal L² inner product for fixed divergence-free l (on the smooth domain); the retained orthogonal Galerkin projector has the same skew identity within its retained space. We use frozen l at each instant only as a linear direction, not as a new independent evolution.

For a constant vector c, T_c u=−c·∇u, translation invariance of the actual quintic Gram functional F and its heat primitive Φ_l implies DF(u)[T_c u]=DΦ_l(u)[T_c u]=0. No constant velocity is added to the finite-energy R³ field. In Fourier variables T_c is multiplication by −i c·ξ, so it leaves each helical spectral energy insertion unchanged. The ordinary five-factor phases also cancel on a closed triad. This is exact uniform sweeping cancellation, not cancellation of variable low-frequency transport.

## 2. Four signed channels of variable transport, plus the heat commutator

For a frozen heat integration parameter a≥0 let f=H_a u, H_a=e^(−νa A), A=−Δ. Then H_a T_l u=T_l f+[H_a,T_l]u. For fixed spectral masks P, write one of the two terms of F as J(f)=<W(f)f,N(P f)>, with W the state-dependent averaged Gram multiplier, or that multiplier composed with P_{>U} for the all-ultraviolet subtraction. Put w=P f, T=T_l, and evaluate W at f. The exact product rule and skew-adjointness give

 DJ(f)[T f]= <(DW(f)[T f]) f,N(w)>
             + <[W,T]f,N(w)>
             + <W f, DN(w)[[P,T]f]>
             + <W f,E_l(w)>,

 E_l(w)=DN(w)[T w]−T N(w).

Subtract the corresponding four channels for the UV term. The first is the spectator-weight variation, the second the test-multiplier commutator, the third the input-cut commutator, and the fourth the intrinsic projected nonlinear commutator. The remaining transport term is DF(f)[[H_a,T_l]u]. No sign or smallness is assigned to their sum.

The moment variation in the first channel is itself a commutator: for any fixed self-adjoint moment multiplier V, D<f,V f>[T f]=<f,[V,T]f>. This applies to P_{>L}, curl P_{>L}, and A P_{>L}, followed by the actual cut average. All five variable-transport contributions vanish for constant c, but sharp-cut crossing contributions must be retained for nonconstant l.

For the full continuum Leray projector only, put L_l=−l·∇, Q=I−Π, e=T_l w−L_l w=Q[(w·∇)l], R=Q(w×curl w). Curl kills e, and R is a gradient. Thus

 E_l(w)=Π[e×curl w + w×[curl,L_l]w + (∇l)^T R],
 [curl,L_l]w=−Σ_j (∇l_j)×∂_j w.

In this formula (∇l)^T R denotes the vector with component Σ_j (∂_i l_j) R_j. With a_l=||∇l||_{L∞,Frobenius},

 ||E_l(w)||₂≤a_l [||w||₂||curl w||∞+||w||∞||∇w||₂+||w×curl w||₂].

This replaces the common advection by strain and projection terms in the intrinsic commutator; it does not bound the other three channels. The same gradient-only formula is not asserted for a finite projector containing a Galerkin cutoff. The numerical checker computes the intrinsic term with the actual retained projector, including its projection defect, rather than dropping it.

Likewise

 [H_a,T_l]=−ν∫₀ᵃ H_{a-b}[A,T_l]H_b db,

 [A,T_l]w=Π[(Δl·∇)w+2Σ_j (∂_j l·∇)∂_j w].

Hence the heat commutator is controlled on each smooth prefix by ν∫₀ᵃ(||Δl||∞||∇H_b u||₂+2a_l||∇²H_b u||₂)db. These are continuum operator identities and bounds, not an unconditional time-integral estimate. The checker verifies the exact algebraic split directly, not the continuum derivative-norm caps.

## 3. Exact nonlinear high-output localization

For c≥2d, n=P_{>c-d}u, w=P_{>c/2}u, z=v−w. Since the low sector has support ≤d and the intermediate sector z has support ≤c/2, triangle support gives

 P_{>c}N(u)=P_{>c}[B(l,n)+B(n,l)+B(v,w)+B(w,z)].

In particular no self-interaction of two modes ≤c/2 creates an output strictly above c. This is about the support of the actual output, not a decoupled model. Define A_j(f)=(2π)^(-3/2)∫ r^j|fhat|, m(f)=||f||₂² and D(f)=||∇f||₂². Projected convolution and Young give

 ||P_{>c}N||₂ ≤ A_0(l)√D(n)+A_1(l)√m(n)
                 +A_0(v)√D(w)+A_0(w)√D(z).

The four terms are transport, deformation and the two high-output bilinear sources. These caps can be inserted for N-tail norms in MOVING-CLOCK36 Q(c,d), keeping the spectral shifts c−d and c/2. Such substitution is not automatically tighter than the measured N norms or another analytic cap. On normalized T³ use Fourier sums with c_F=1 separately.

## 4. Translation-invariant correction bound

For any constant vector c(t) chosen at the current state, define N_c=N(u)−T_c u. By linearity in the direction and §1, C_ell(u)=DΦ_ell(u)[N_c] exactly. Thus every CLOCK36 directional magnitude cap remains valid when N is replaced by N_c (also all its output-tail norms), and one may take the minimum with the original cap. The spectator dot products can be kept signed; adding T_c does not alter their real energy rates. In the numerical cap they are bounded by absolute magnitudes, as in CLOCK36.

An available choice minimizes ||P_{>B/2}(N−T_c u)||₂ over c∈R³ by solving a real 3×3 positive semidefinite Gram least-squares system. This minimizes that norm, not the entire CLOCK36 majorant. The exact correction is invariant under the choice; no time derivative of c is used. Even when a mean-zero flow has zero best sweeping vector, the original bound remains available. No assumption of existence of a single translation removing variable transport.

The inherited first-hit statement is therefore unchanged except for this equivalent direction: liminf_K ∫ C_(T_K−t) dt ≥4ν²h_*/S² at a hypothetical endpoint, under all earlier premises. A strict upper gap for the new joint directional bound would exclude the endpoint. We have not proved the gap. In particular variable transport, sharp-cut commutators, high-high production and the time concentration of the residual remain open.

## 5. Completed local replays and pending CORE jobs

Used unchanged CLOCK36/CLOCK35/UV34 full retained periodic NS solver, normalized T³, ν=.02, T=.01, M=1,B=2,U=4, d=1, output cut panel c=2,4,6,8. Three completed configurations (the same multiscale seed41632, n24 and n32 dt=.005, n24 dt=.0025); 35 full NS RK stages, 87 heat nodes and 44 high-output tail groups at step endpoints. The exact transport and directional splits and every sampled tail inequality pass. Max L² force split 1.08438394e−15; max constant-transport derivative 4.58706892e−15; max complete four-channel transport commutator defect 3.16413562e−15; max heat commutator split 1.53707342e−15; max tail split 1.09799830e−15; max derivative linear split and translation gauge invariance residual 1.42108547e−14. Max sampled Q4 edge 1.52964974e−5; all three below .001 diagnostic. Refined 24³ max moving ledger residual 7.82423085e−12. These reproduce CLOCK36 signed integrals, not independent holdout. Same-stage RK4 quadrature and finite heat quadrature, no interval/continuum enclosure. The numerical least-squares gauge is audited by injecting a prescribed translation direction; it is not an independent altered NS trajectory.

Representative multiscale32: ∫C=.0018986753998498221; transport .00001616983894586118; deformation .000005192852785240304; high-high .0018773127081187207. Approximately 98.875% of the net signed correction in this particular example comes from high-high. The frozen transport .000016178188020327972 and heat commutator −8.349074466780177e−9 sum to the transport. Four frozen transport contributions: spectator 8.609196405826739e−7, test 1.928413554161822e−5, input-cut −1.7783488600888667e−6, intrinsic −2.1885183017840625e−6. Signed channels can reinforce or cancel; the measured fractions are not universal. The sampled band-cap integral decreases only from 476.87518788725595 to 474.8612341438145 (about .422%); still many orders above actual correction, explicitly a weak improvement, not closure.

Local broad40 attempt timed out after finishing the refined multiscale replay; no new broad result or broad resolution claim. Six planned CORE matrix jobs include the three completed local configurations and broad40/broad48 dt=.005, broad40 dt=.0025. The latter three remain pending independent execution. Parent CLOCK36 CI 49233884775 was already audited, all six jobs SUCCESS; this does not certify the new TAIL37 checks. No new R³ DNS, native CORE binary proof dispatch, or proof-ledger admission.

## 6. Reproduction

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check37.py 0 (case indices 0..5). Existing sibling modules are imported unchanged. Local completed source SHA256 f5f549fde919528f766732cfd2b8710504b9d7ec6893726a1793988f618d6cc5; Git blob 68ae43cde1bb193b85258d61cf63807c5786d7ab. Local completed summaries and CI workflow are committed. Parameters, cutoff panel, injected translation direction, and case panel chosen autonomously. Next priority: control the nonconstant transport commutator (especially spectral boundary) and genuine high-high insertion using their signed joint time integral, not separate universal cancellation claims. R³ OPEN.
