# Unified all-dyadic orientation kernel and actual signed heat-overlap bridge

Status: PROVED single positive weighted storage containing all diagonal and offdiagonal actual orientation blocks, finite total variation with strengthened mixed normalization and one convex entropy budget. PROVED exact signed high-curvature temporal resolvent identity and weighted L¹ overlap bound on capped/growing records. OPEN matching critical unweighted F2 or I_b transfer. These are complementary identities, NOT two independent dissipative reserves. No new J_E/A, H4 future bound, or 3D3/4 debit.

## 1. Whole-spectrum positive max-scale kernel (actual full orientation)

Let raw U=||u||²,Z=||ω||², M=max past Z≥M0>0, fixed nonzero initial U0, viscosity ν. Choose reference K0>0. Cover R³ by disjoint sharp Fourier shells: shell 0 all |k|≤K0 (INCLUDING arbitrarily small nonzero frequencies), shell n≥1: K_{n−1}<|k|≤K_n, K_n=2^n K0. No positive lower wave number for bottom shell. Let P_n denote shell projection, P_{≤n} cumulative lowpass. On smooth prefixes all derivatives and L² series are defined. For derivative order m=1 or 2, T_j=∇^m P_jω, T_{≤n}=Σ_{j≤n}T_j. Orientation A_a(ω)=I−ωωᵀ/(|ω|²+a) for fixed a>0, uses entirely unfiltered actual ω. Define
 C_jk=∫T_j·A_a(full ω) T_k, B_n=∫T_{≤n}·A_a T_{≤n}.
Then B_n=Σ_{j,k≤n} C_jk, diagonal and offdiagonal signed with C_jk=C_kj. Original full F_m integral is limit of B_n as n→∞ at each smooth time, not assumed uniform.

CORE all-dyadic note 7b482ffabef1997e0c6c71d2536bb54b5df4b0a8 uses max-scale weight 1/(M K_max^(2m+3)). Strengthen by actual mixed normalization from earlier adaptive note:
 E_n^*=min(M,U0 K_n²), w_n=1/[E_n^* K_n^(2m+3)].
For each time w_n>0 decreases in n, tends zero, and Δw_n=w_n−w_{n+1}≥0. Exact max-scale kernel
 S_m=Σ_{j,k≥0} w_max(j,k) C_jk
    =Σ_{n≥0} Δw_n B_n≥0.
Indeed w_max=Σ_{n≥max}Δw_n; expanding each cumulative lowpass square gives same ordered pairs, hence factor 2 on j<k, not independently credited appearances. Finite truncations have expected terminal w_N B_N term; the infinite identity is justified by absolute sum using |C_jk|≤||T_j||₂||T_k||₂, dyadic Schur and both velocity/vorticity lower norms. For j≤k, in branch E_k^*=M use bound C K_k^-3 (K_j/K_k)^m sqrt(Z_j Z_k)/M; in branch U0K_k² use C K_k^-3 (K_j/K_k)^(m+1)sqrt(U_j U_k)/U0. Here Z_j=||P_jω||² and U_j=||P_j u||², ΣZ_j=Z, ΣU_j=U. Sum finite since m≥1 and K0 fixed. No assumption monotonic B_n (cross may have either sign).

## 2. ONE total variation bound, no repeated entropy debit

For any cumulative lowpass T=T_{≤n}, prior convex orientation identity (CORE c5d355 and strengthened adaptive note) is exact:
 B_n'=2∫(A_a T):T_t+2∫(A_a T):(u·∇T)+∫T·DA_a[q]T
       +ν∫A_a:Δ(T⊗T)−ν∫T·D²A_a[∇ω,∇ω]T.
This separates actual nonlinear Fourier production in T_t, old orientation/transport modulation, paired diffusion, and full entropy-coefficient response. No reset or assumed sign. The orientation tensor uses actual ω and q; the pressure absence in energy-like pairing does not freeze full strain evolution.

Put E_n=min(Z,K_n²U)≤E_n^*. Actual Fourier bounds ||T||₂≤C K_n^m√E_n, ||T||∞≤C K_n^(m+3/2)√E_n. Nonlinear T_t uses vorticity curl P(u×ω) bound C K_n^(m+5/2)√UZ and velocity stress bound C K_n^(m+7/2)U; minimum C K_n^(m+5/2)√(U E_n). Thus summed weighted nonlinear+transport derivative ≤C√U ΣK_n^-1/2, paired viscosity ≤CνΣK_n^-1, q-induced orientation ≤C√Z ΣK_n^-3/2, all time integrable on finite T with ∫Z and U bound. No relation K_n≤M is needed.

For the indefinite orientation-coefficient diffusion term, do NOT sum a uniform full entropy price separately over infinitely many n. Instead actual dyadic Bernstein gives
 K_n^-(m+3/2)||T_{≤n}||∞≤C Σ_{j≤n}2^{-(m+3/2)(n−j)}√Z_j,
 K_n^-(m+5/2)||T_{≤n}||∞≤C Σ_{j≤n}2^{-(m+5/2)(n−j)}√U_j.
Discrete ℓ¹*ℓ² convolution yields summed squares ≤C Z and C U respectively. On branch E_n^*=M use first inequality, on branch E_n^*=U0K_n² second. Hence
 Σ_n w_n ||T_{≤n}||∞²≤C(Z/M+U/U0)≤2C.
The exact Hessian domination ||D²A_a[v,v]||≤8/√a D²Φ_a[v,v] (Φ_a=√(|ω|²+a)−√a) means the whole infinite coefficient sum is paid ONCE by C_a ν∫D²Φ_a[∇ω,∇ω], bounded by the direct convex entropy identity from original energy. This is the actual summed entropy ownership, not a series of independent claims on the same square.

All K_n are fixed shells, so only M-dependent weights move. w_n'≤0, nonzero a.e. only where E_n^*=M≤U0K_n²; at a switch AC min chain has no jump. Using B_n≤||T||₂²≤C K_n^(2m) E_n,
 Σ_n |w_n'| B_n≤C (M'/M)Σ_{K_n≥√(M/U0)}K_n^-3≤C U0^(3/2) M'/M^(5/2).
This is integrable over every positive initial record. For derivative of Δw_n B_n use |Δw_n'|≤|w_n'|+|w_(n+1)'|. Do NOT assume B_n≤B_(n+1): use its monotone envelope K_n^(2m)E_n≤K_(n+1)^(2m)E_(n+1) and the same shifted bound. Similarly Δw_n≤w_n. Hence Σ ∫|d(Δw_n B_n)/dt| finite, yielding one actual full-history TV bound for S_m. Its value and all signed layer transfers are controlled with no assumption on number/ordering of modal events, and stronger weight than CORE whenever U0K_n²<M. This is not a second budget: it is one combined diagonal/cross identity.

## 3. Actual critical gap and migration

Original unweighted ∫F_m is limit Σ C_jk without w_max. Positivity of S_m and finite TV do not imply unweighted bound or criterion: w_n→0, and cross terms signed. For centered source with log weight W=b−B, b=log(1+ρ/ε), ρ=|ω|²/Z, B=∫ρ b, r=ρ+ε, g local centered net production, replacing A_a by W A_a keeps algebraic max-scale identity but loses positivity. Its material coefficient law includes exactly
 (D_t−νΔ)(W A_a)=(ν|∇log r|²+2g/r−B') A_a + W DA_a[q]
                   −ν W D²A_a[∇ω,∇ω]−2ν∇W·DA_a[∇ω].
The same B_n' product formula with W A_a retains these migration terms, actual Fourier production T_t, paired diffusion and no separately added low advection of W. No finite cumulative estimate follows from A-only TV: diffusion piece of g/r contains −ν|∇ω|²/(|ω|²+ε Z), only crude νA/(ε Z) not known integrable; B' signed covariance and W times convex entropy weight not uniformly paid. Thus the original centered curvature source and I_b remain unclosed, even after this stronger combined kernel.

## 4. Exact temporal heat-overlap kernel for actual centered high curvature

This is a distinct signed identity, not another dissipative reserve added to §2. Let H_H=P_H∇²ω be actual high Hessian tensor with moving smooth or fixed cutoff uniformly supported at |k|≥K0>0. Let P_* be fixed sharp projector onto |k|≥K0/2 so P_*H_H=H_H and likewise time derivative on prefixes. For actual W=b−B (above), define self-adjoint signed operator
 K_W=P_*∫₀∞ e^(-sL) M_W e^(-sL) ds P_*, L=−Δ.
On smooth prefixes W bounded, high projections give convergence. Fourier kernel on projected sides is (2π)^(-3/2) Ŵ(k−l)/(|k|²+|l|²), with constant −B diagonal. Thus exact Sylvester identity LK_W+K_W L=P_* M_W P_* and signed time storage E_W=<H_H,K_WH_H>. If H_H,t=−ν L H_H+𝓕_H with actual full nonlinear vorticity Hessian source and moving P_H term, then
 E_W'=−ν∫W|H_H|²+2<K_W H_H,𝓕_H>+<H_H,K_{W_t} H_H>.
This captures real temporal heat overlap with k²+l² denominator, all phases and old/regenerated cross retained. No assumption of independent impulses. A general AC scalar weight w(t) gives exact integration
 ν∫ w∫W|H_H|²=−[w E_W]+∫w' E_W+∫w[2<K_WH_H,𝓕_H>+<H_H,K_{W_t}H_H>].
For the actual normalized V_h factor 2ν²/Z include w=2ν/Z times any further weight, and its true derivative −2ν Z'/Z², not a frozen normalization.

Transport may be combined exactly with W_t. Let B_adv=u·∇ skew, H_H,t=−νLH_H−B_advH_H+P_H F_H+G_K, G_K=[B_adv,P_H]H+dot P_H H. Then advective pairing plus W_t gives
 <H_H,[K_{D_tW}+[B_adv,K_W]−K_{B_adv W}]H_H>.
For unprojected heat integral A_W, [B_adv,A_W]−A_{B_adv W}=∫([B_adv,e^-sL]W e^-sL+e^-sL W[B_adv,e^-sL])ds, and
 [B_adv,e^-sL]=−∫₀ˢ e^(-(s−τ)L)[B_adv,L]e^-τL dτ,
 [B_adv,L]=2div(S∇).
With fixed P_* add its two actual commutators [B_adv,P_*] on left/right; inside these expressions keep at least the other high projected semigroup factor for convergence. Thus material W and actual strain commutator govern transport overlap, not two independent advective terms. All identities on smooth prefixes; no uniform bound of this signed kernel forcing established.

Endpoint lower E_W≥−(B/2)||L^-1/2 H_H||²=−B A_H/2 since W≥−B. At growing records A_H≤A≤C M³ and B≤C(1+L), so raw-weight endpoint/weight upper terms are paid for w=M^-3(1+L)^(-p), p>2, via same record derivative integral as prior. This is lower endpoint only, not uniform positive E_W bound. If normalize by Z, true extra Z' derivative remains and cannot be dropped off-record.

## 5. Genuine dyadic time-L1 gain of overlap storage

For high sharp dyadic H_j,H_k at K_j=2^j K0 for j≥0 (irrelevant exact initial half shell absorbed in K0), let A_j=||L^-1/2 H_j||²≈K_j^-2||H_j||₂². For j≤k and p≥2, Fourier Bernstein/heat yields
 ||e^-sL H_j||_{2p/(p−2)}≤C K_j^(3/p)e^(-s c K_j²)||H_j||₂,
 ||e^-sL H_k||₂≤e^(-s c K_k²)||H_k||₂.
Using ||b||_p≤p ε^-1/p and integration in s gives
 |<H_j,K_b H_k>|≤C ||b||_p K_j^(3/p) [K_jK_k/(K_j²+K_k²)]sqrt(A_j A_k).
Choose integer p=max(2,j+1); K_j^(3/p) bounded relative fixed K0, so ≤C_{ε,K0}(1+j)2^(-(k−j))sqrt(A_j A_k). This exact heat-overlap denominator yields real dyadic separation suppression. Sum all ordered pairs by 2ab≤a²+b² and geometric kernel to get
 0≤E_b≤C Σ_j(1+j)A_j≤C A_H[1+log(1+B3_H/(K0² A_H))]
                    ≤C A[1+log(1+B3/(K0² A))].
The last step uses Jensen of log over actual A_j weights and monotonic x log(1+y/x); case A_H=0 gives E_b=0. Constant center diagonal contributes E_W=E_b−B A_H/2.

On actual cap A≤a_cap M³ the already proved ν∫cap B3/M⁴ finite and ν∫A/M² finite imply weighted time-L1
 ∫cap E_b/[M²(1+L)]<∞, L=log(M/M0).
Indeed set x=A/M²,y=B3/M⁴ and split log(1+B3/(K0²A))≤C(1+L)+log(1+C y/x), then x log(1+C y/x)≤C y. On true growing/comparable records B≤C(1+L) (normalized density Jensen), so also ∫ |E_W|/[M²(1+L)] finite there. Off-record cap alone may not control B if Z small; no assertion for full signed E_W time L1 there. This is actual weighted time-L1 storage, NOT uniform endpoint upper, control of E_W', or absolute integral of original curvature V_h. The actual forcing and W/material commutator in §4 still require signed bounds; cannot infer them merely from finite E_W time-L1.

## 6. P4 exact spectral channels as acceptance test, not orientation proof

P4 archive 417221e7b1e85115f631ffd07090e8faf743537c certifies first100 true growing periodic records: low energy receives on 100/100, low-mediated HM+HH high s3 spectral curvature production positive on 99/100 (HH alone cumulative sign unresolved). In unprojected constant-weight limit H_H=∇²curl P_Hu, actual mediator m/donor j channel 𝓝_{H←j}^{(m)}=∇²curl P_H[−ℙ(u_m·∇u_j)] satisfies
 <H_H,𝓝>=Re Σ_{k∈H}|k|⁶ overline(û(k))·N_{m,j}(k).
This exactly matches s=3 nonlinear spectral curvature production for low mediator and H/M donor (factor2 if differentiating norm²); H←L via L zero by support. Low receive is s=0 energy, no contradiction of units. Actual transverse contraction replaces 2<H_H,𝓝> by 2<Q_N H_H,Q_N𝓝>=2<H_H,𝓝>−2Σα_H N·𝓝 plus real projection evolution/commutator, W migration and normalization. Those projected geometric signs are not established by P4 spectral signs. Constant W=w0 in §4 gives E_W=w0 A_H/2 and resolvent forcing weighted |k|⁴, i.e. s=2; it INTEGRATES the physical s=3 curvature term through heat equation, not the same instantaneous channel. This distinction prevents pretending spectral mediator evidence already proves F2 regeneration or global closure.

Combined positive dyadic orientation TV, weighted temporal overlap and actual periodic spectral evidence are rigorous pieces in their own domains. They do not yet bound the unweighted full F2, original I_b or cumulative critical high-high projection/weight/pressure residual on R³. No assumption of monotonic donor, fixed phase incoherence, geometric K growth or forced response. GLOBAL REGULARITY — OPEN.
