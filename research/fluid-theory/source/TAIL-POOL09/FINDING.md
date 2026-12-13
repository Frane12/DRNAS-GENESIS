# TAIL-POOL09 — pooled dyadic energy, sharp strain gate and active restart
2026-12-13. Conditional R³ continuation, not a proof of general regularity or a claim of bibliographic novelty. Extends TAIL-GATE07 (30c917ea), HYBRID-RENEWAL08 (5bb87455), FT31-SHARP-TURN01 (2410ce65). During this cycle main advanced to RENEWAL-ENERGY09 (6349dff2) and then cb8b34008cc147eda9ba0dd273e9777f149a7f8c. Both concurrent changes were read; the latter indexes PHASE07–LOCAL24, also read. Separate new path, no overwrite of parallel files. In particular keep its local-window counterexample and signed-memory/LOCAL24 limitations.

## TP9.1 Cumulative dyadic budget, not independent caps
Assumptions: smooth unforced incompressible R³ NS on [0,T), finite T, ν>0, real solenoidal H^s initial data, s>5/2, physical Lebesgue integrals, unitary Fourier transform with radian wavevector. For fixed dyadic m and w=P_{>=m}u define F_K=||P_{>=K}u||₂²/2 and M=sup_{K>=m,dyadic} KF_K at a fixed t; M=0 gives w=0. For a band [l,r), write E=integral |uhat|² over its frequencies, a=(r^5-l^5)/5. For symmetric real traceless B of Frobenius norm 1, sphere mean |P_n B n|²=1/5 (SIGNED05). Cauchy and Fourier inversion bound the band strain contraction by sqrt(a E)/(sqrt(10) pi). Sum for a common B before taking supremum over B. The energies of disjoint consecutive bands with left endpoints K_j obey the shared constraints T_j=sum_{i>=j} E_i<=2M/K_j, even when the final band stops at R.

Weighted capacity lemma: choose positive E*_j with tails exactly equal to those caps, and let q_j=sqrt(a_j/E*_j). When q_j is nondecreasing, Abel summation gives sum q_j E_j = q_1 T_1+sum_{j>=2}(q_j-q_{j-1})T_j <= sum q_j E*_j. Concavity (or AM-GM) sqrt(a_j E_j)<=sqrt(a_j E*_j)/2+q_j E_j/2 proves sum sqrt(a_j E_j)<=sum sqrt(a_j E*_j). This is an upper bound on the scalar relaxation, NOT a per-shell claim E_j<=M/K_j.

For R=Lx, L dyadic, 1<=x<2, choose split x0=23/20. If x>=x0, separate full bands [K,2K) for m<=K<L and partial [L,R). Assign E*=M/K on the full bands, E*=2M/L on the partial. All tails saturate. Full-band q increases by factor 8 as K doubles; comparison between last full and partial q reduces to x^5>=63/32, true for x>=23/20. If x<x0, group last full [L/2,L) and partial [L,R) into one band [L/2,R) with E*=4M/L, leave earlier full bands E*=M/K. Its marginal squared q=(x^5-1/32)L^6/(20M) is at least the previous band's 31 L^6/(1024*20 M); all grouped caps saturate. If L=m in the latter case, enlarge the one band down to m/2, where w has zero spectrum; E<=2M/m<=4M/m, so no assumption below m. Missing earlier bands can be included in the geometric series upper bound, never assumed to carry actual energy. At R<=m low projection is zero.

Geometric sums give
f(x)=[sqrt(31/5)/3+sqrt((2/5)(x^5-1))]/x² (separate)
g(x)=[sqrt(31/5)/12+sqrt((4/5)(x^5-1/32))]/x² (pooled).
On the respective intervals [23/20,2] and [1,23/20] both are bounded strictly by c=1113/1000. Exact rational outward-square-root proof below covers every x. Thus
||P_{<R} S_w||∞ <= b R², b=c sqrt(M)/(sqrt(10)pi).
Dimensions M=L^4/time², b=L²/time, strain=1/time. No lattice/periodic volume average substituted for R³.

## TP9.2 Continuation, windows and mixed strain
Repeat TAIL-GATE07 layer-cake with a=0: (|S_w|-b s)_+<=|P_{>=sqrt(s)}S_w|. Squaring, integrating over x,s and using Plancherel gives int |S_w|³<=3b||grad S_w||₂². For b=0 use w=0. Betchov I(w)=-4 int det S_w, trace-free |det S|<=|S|³/(3sqrt(6)), ||grad S_w||₂²=P_w/2, P_w=||Delta w||₂². Consequently
I(w)-νP_w <= ν P_w(theta-1), theta=sqrt(M/(Cν²)), C=15pi²/c²=5000000pi²/412923=119.50901743290345.
Given limsup_{dyadic K->infty} K sup_{t<T} F_K(t)/ν²<C, fix m so M<Cν² uniformly. The high remainder is nonpositive; mixed low strain below is bounded for fixed m by the L² energy. Gronwall bounds H¹ uniformly, implies continuation. Equivalent full-window sufficient conditions from HYBRID08: limsup max(h_K,r_K/(1-e^(-2alpha)))<C with all full sliding windows length alpha/(νK²), initial partial h_K and signed r_K normalized by K/ν². alpha=1 gives full-window threshold 103.33523070929218 (partial threshold 119.50901743290345); signed memory at output 2K threshold C/2=59.754508716451724 in normalization K/ν². Relative threshold increase 23.1242467% over TAIL-GATE07, not a speedup or a claim of optimality.

Additional independent mixed estimate: v=P_{<m}u, G=||grad u||₂², G_w=||grad w||₂², f=G_w/G, L_op=||S_v||_{∞,op}. For S=S_u, W=S_w and A=S_v, trace cyclicity gives tr(S³-W³)=tr[A(S²+SW+W²)] after cycling factors. Using I(u)=-4/3 int tr S³, matrix trace Cauchy, and ||S||₂²=G/2,
|I(u)-I(w)| <= (2/3)L_op G(1+sqrt(f)+f).
This improves the previous Frobenius L_F G(1+sqrt(f)+f) since L_op<=L_F, and even L_op<=sqrt(2/3)||S_v||_{∞,F} by tracelessness. For fixed m, L_op<=L_F<= (2pi)^(-3/2)sqrt(4pi m^5/5)||u(t0)||₂ on [t0,T). Orthogonal spectral decomposition gives G'/2+νP_v <= (2/3)L_op G(1+sqrt(f)+f)+I(w)-νP_w.
Use FT31-SHARP-TURN01 C_M=1/(3sqrt(6)pi), C_S=(2/pi)^(2/3)/sqrt(3), beta=min(theta,C_S||w||₃/ν), z0 and z_opt as in HYBRID08, H_beta(z)=min(beta z^4,z³)-z^4. The constrained high bound is C_M^4 G_w³ H_beta(z_opt)/ν³; z>=z0 and maximizer unchanged in form. For G_w=0 set contribution zero; G=0 implies zero field. Open integral int [H_beta(z_opt)]_+ f³ G² dt; energy only controls int G dt, not this weighted G² integral.

## TP9.3 Combination with concurrent RENEWAL-ENERGY09
Set a_n=(4/3)L_op(1+sqrt(f)+f), A_n(t)=int_{t0}^t a_n, h_n=(256/27)H_beta(z_opt), Psi_n=max(h_n,0), cν=1/(13824 pi^4 ν³). Then G'+2νP_v<=a_n G+cν h_n G_w³. For G>0 differentiate e^{A_n}/G, and use -dU=2νG dt, U=||u||₂². The nonnegative budget B_n(t)=int_{t0}^t e^{A_n} Psi_n f³ (-dU) gives
e^{A_n(t)}/G(t) >= 1/G(t0)-B_n(t)/(27648 pi^4 ν^4).
If G(t0) B_n(T)<27648 pi^4 ν^4, continuation follows. On the same field and fixed cutoff, a_n<=a_old, theta_n<=theta_old, beta_n<=beta_old, and max_{z>=z0} H_beta is nondecreasing in beta. Therefore B_n<=B_old for the NONNEGATIVE budget (not necessarily signed budget with credits). This tightens RENEWAL-ENERGY09 without changing its threshold or pretending finite energy proves sufficient smallness. That note's scalar negative control remains valid.

## TP9.4 Rational verification
The following self-contained exact verifier covers all 10000 intervals, not a sampling assertion. Results: pooled 1500, separate 8500, max upper 486192270860857/437054700000000 = 1.112428881009304; margin 249610239143/437054700000000 > 0. Extra local rational regression of 2400 feasible energy reallocations passed; proof is Abel and concavity, not sampling.
```python
from fractions import Fraction as F
from math import isqrt
D=10**14; N=10000; c=F(1113,1000); split=F(23,20)
def sqrt_up(x):
    assert x>=0
    y=F(isqrt(x.numerator*D**2//x.denominator)+1,D)
    assert y*y>=x
    return y
s=sqrt_up(F(31,5))
assert split**5>F(63,32)
assert (1-F(1,32))/20>F(31,1024*20)
rows=[]
for i in range(N):
    a=1+F(i,N); b=1+F(i+1,N)
    if b<=split:
        v=(s/12+sqrt_up(F(4,5)*(b**5-F(1,32))))/a**2
    else:
        assert a>=split
        v=(s/3+sqrt_up(F(2,5)*(b**5-1)))/a**2
    assert v<c
    rows.append(v)
assert max(rows)==F(486192270860857,437054700000000)
assert c-max(rows)==F(249610239143,437054700000000)
assert 15/c**2==F(5000000,412923)
```
Both numerators increase on x>=1; denominator x²>=a², so each rational interval majorant is valid.

## TP9.5 Archived full 3D periodic field diagnostic — not R³
FT31-J run 48820922888, original 3 ZIP SHA-256 verified locally against archived digests, 24 full fields at t=8.8,...,9.5, N96 dt=.0125/.00625, N128 dt=.00625, ν=.003, strict |k_i|<N/3, normalized T³ spatial mean. No repeat time integration. For every radial band intersected with this symmetric cube, the discrete quadratic angular form Q(B)=sum |P_{k/|k|}Bk|² for traceless real symmetric B is invariant under signed permutations. Its orthogonal diagonal-traceless and off-diagonal subspaces each have one eigenvalue; sign symmetry eliminates cross terms, permutation symmetry makes all off-diagonal diagonal coefficients equal and the diagonal form scalar on the zero-sum subspace. Evaluating B=diag(1,-1,0)/sqrt(2) and B=(e1⊗e2+e2⊗e1)/sqrt(2) gives sums of (k1²+k2²)/2-(k1²-k2²)²/(2|k|²) and (k1²+k2²)/2-2k1²k2²/|k|². Take maximum A_band. Each band's actual energy E from Fourier series coefficients yields strain bound sqrt(E A_band). Sum completed dyadic bands and actual partial band, take sup of this sum/R² at R just above every lattice radius (only jumps can maximize). This gives b_lat, using actual modal energies. Independent-cap comparison b_ind uses E<=2M/K in each band with same angular form. It is not the R³ TAIL-GATE07 coefficient. On a given field layer-cake and determinant yield I(w)<=2b_lat P_w/sqrt(6).
New evaluations: 24 fields x 3 cuts m=4,8,16=72, all cubic and signed-stretch upper-bound numerical checks passed; max utilization int |S_w|³/(1.5 b_lat P_w)=.0052808850, max I(w)/(2b_lat P_w/sqrt(6))=.0021342958. Cubic |S|³ quadrature floating, not exact interval; determinant integral has no aliasing under strict cubic cutoff. b_lat/b_ind=.6056098262–.7580428396 (24.2–39.4% tighter). Actual I(w)-νP_w<=0 for all 72, maximum -9.3987365925 in normalized means. Nevertheless sufficient gate theta_lat=2b_lat/(sqrt(6)ν)<=1 passed ZERO of 72: m=4 theta 318.110–325.411, m=8 252.446–257.133, m=16 157.585–166.952. Thus the absolute strain bound remains extremely conservative on these fields. At N128 fine t=9.2, m=4/8/16 I=23.3429063/10.5378084/1.58242475, νP=34.2930951/33.4163918/27.7345627. These are isolated high-projection self-interactions, not the net full G' or actual high-band G' including interactions. No spatial/time convergence assertion for these new diagnostics beyond the recorded grid pair; no independent new initial families, no interval validation. Initial summary serialization failed on numpy int64 after 72 rows were written; fixed serialization and recomputed summary directly from complete saved rows, not a second integration.

Archive provenance: n96 d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff; n96fine 2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be; n128fine bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1. Local files check.py SHA256 60592a236438a5935c846848e14e2b3ebf829b612126b23ae5c8dbcef2d010b7; result.json 85210b9f576afa35c0d88adf9467666461026fa7e782434bbd3c101a3fecaaa5; archive_audit.py 26340faeab22f8c9e5933b3c54ecaa53d06a8e2cbeab7da0b33ffa344f9feb42; archive_rows.json 7ac79ea5e71c00159516fc1289a48d1e56724a2bb6c4f2ffdad0352854f09618; archive_summary.json 2e8c9b4affef75381e33dadb64f234f90540b743ddc74bbed8e9e2491d840a17. Repro: local script, three original ZIPs as ft31j-{n96,n96fine,n128fine}.zip, NumPy/SciPy FFT. Source and local package available in current cycle; no claim binaries uploaded.

## TP9.6 Source index and continuation queue
Read original 2.6 PDFs first 2 pages (71-page synthesis, 57-page theory), plan 11.12.2026 pp.1–10, preserving their distinction between diagnostic packages and new constitutive physics. Local HYBRID08 parent PDF 400 pages SHA256 b407d625e554a794faa94ba8d33f24aa54229ce9a988bd3bc45eb594f6c567b5; TAIL-POOL09 local successor 403 pages SHA256 a4820b01b37b01787fa5e331bec7e9c5f81ff2981f298910ddcd610739f568d9, all 400 parent page texts unchanged; appended three pages rendered/inspected. Concurrent RENEWAL-ENERGY09 integrated analytically, not its entire separate document. Binary import EXIT63 still pending; no full source genealogy of reported 2.03/2.22 prefixes recovered. EXIT68 #413 open at d822188d, EXIT67 #412 open at 2ee050fc, EXIT69 #414 merged at 3817512b; read bodies, per-head pull_request runs query returned empty; d2/z/y and terminal chi^-1 at 2.4 still open, no new clock claim. 25 open PRs listed initially; repository README confirms CORE/GENESIS/NEMESIS/NHC/Memory Firewall and Director architecture, exact MATH1–6/MATH-GUARD executables not inventoried (code search returned no matches). No workflow listing/dispatch connector action, no new native run, no alteration of runtime/automation, no repeat expensive DNS. CORE-RENEWAL-4-8-16 earlier archived scope preserved. Future priority: reduce signed angular-coherence gap in real strain vs bound; certify time-weighted active-energy budget or special-family full-space residual, not infer universal smallness. Choices made independently: cutoff split 23/20, rational c, three archived fixed cuts, lattice symmetry form, and positive-budget combination. No independent expert review. R³ general regularity OPEN.
