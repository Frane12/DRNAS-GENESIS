# Joint F₀–Z evolution, superlinear sink, and actual polynomial-sector estimate
24 Dec 2026. **Exact/rigorous R³ partial estimates** on smooth finite-energy decaying prefixes; no global closure. Companion JOINT-GRADIENT-RECORD-COERCIVITY.md and previous single joint heat ledger.

Write F₀=||B⁰||²/2, G_B=||∇B⁰||², N=⟨B⁰,N_B+M_B⟩. Full dynamics:
```
Z′ = 2(P−D)=2H, E′=−νZ,
F₀′ +νG_B=N.
```
Previous universal coercivity νG_B≥cν F₀^(5/3)/Z^(4/3), derived in R³ via weak L¹ pressure projection and homogeneous Sobolev. For positive Z, X=F₀/M² is the same stock measured against the nondecreasing record M (not a physical damping term). EXACT:
```
X′ +νG_B/M² +2X L′ = N/M².
```
Consequently
```
X′ + cν(M/Z)^(4/3)X^(5/3) +2X L′ ≤ N/M².
```
On a full record block, including all dips and recharges, integrate this equation with the genuine viscosity term once. The lower coefficient is at least cν and is larger during true off-record drops in Z/M. The mathematical normalizer term 2X L′ is separate, not an actual negative raw F₀′. This does not assign sign to N or assume storage decay. On the smooth nontrivial branch Z>0; zero cases follow by triviality/continuity.

## Genuine analytic upper bound for the combined polynomial source (not its separate signs)
Put s=|S|² and V₄=||g||₂². Because S tracefree in 3D,
```
||A⁰||₂=||s||₂/√6,    ||K⁰||₂=2||s−g/2||₂/√6
```
by Cayley–Hamilton and exact projection norm identity. Since K⁰=B⁰−A⁰,
```
2||s−g/2||₂≤√6||B⁰||₂+||s||₂
⇒ ||s||₂≤√6||B⁰||₂+||g||₂.
```
Pointwise |G|²=s+g/2, hence ||G||₄⁴≤C(F₀+V₄). All identities are global full fields, not independent choices of tensors.

Define N_poly as the joint Frobenius pairing
```
N_poly = ⟨B⁰,ℒ(−2tr G³−2S:K)−{S,S²+Ω²+K}⁰⟩.
```
It includes exact internal pressure cancellation from NONLINEAR-STORAGE-GRADIENT-SPLIT.md. Bound the total pairing after retaining the signed groups. Calderón–Zygmund strong L^{9/5} pressure Hessian estimate ||K||_{9/5}≤C||q||_{9/5}≤C||G||_{18/5}², strong L⁶ bound of ℒ*, and Hölder give
```
|N_poly|≤C||B⁰||₆||G||_{18/5}³
 ≤ C G_B^(1/2) Z^(1/6)(F₀+V₄)^(2/3).
```
The interpolation uses 1/(18/5)=(1/9)/2+(8/9)/4. Homogeneous Sobolev used on B⁰. Young, spending at most ONE QUARTER of the actual joint heat sink, yields
```
N_poly≤(ν/4)G_B+Cν^(-1) Z^(1/3)(F₀+V₄)^(4/3).
```
Retain 3νG_B/4, use its coercive lower bound cν F₀^(5/3)/Z^(4/3) (smaller constant). On the actual pressure-positive set P′_p>0, the exact identity 4F₀−||q||²−V₄/12>0 forces V₄<48F₀, no new hypothesis. There the polynomial source's scalar remainder has exponent 4/3 in F₀, whereas the retained gradient penalty exponent is 5/3:
```
F₀′ + (3ν/4)G_B ≤ Cν^(-1) Z^(1/3) F₀^(4/3) + I_transport + ⟨B⁰,M_B⟩
```
at such times, with exact I_transport and mixed viscosity retained. A fixed additional fraction of the remaining joint heat absorbs this polynomial remainder when F₀≥Cν^(−6) Z^5 (explicit conditional sector), without asserting the trajectory enters it. This is a genuine bound for the specified polynomial part. It is not a bound for the entire nonlinear/mixed source.

## Why this has not yet closed the critical cumulative record source
The threshold is of critical record scaling Z^5, not a record-independent threshold. On advancing records Z=M, using X=F₀/M², V_*=V₄/M², the polynomial remainder divided by M² is of order ν^(-1) M(X+V_*)^(4/3); the retained gradient sink is order ν X^(5/3). The M factor cancels into the finite energy clock only on integrating records, but the X power and repeated recharges still need control. The critical threshold for X is proportional to ν^(−6)M³. Negative pressure-source times cannot be selectively removed from the causal F₀ heat identity without retaining boundary contributions. No such restriction is made here.

The true transport commutator and mixed viscosity are still present; no bound for them is claimed by this polynomial estimate. The original signed causal source remains the open obligation, not a new renamed conjecture. The weighted block coercivity of JOINT-GRADIENT-RECORD-COERCIVITY.md uses each actual c_n once; the already proven c_nΔJ_r,n contradiction remains conditional on an actual O(1+L²) upper bound. No universal dominance of viscosity or global regularity has been proved.

## Independently verified completion of the nonlinear transport estimate
There is no need to leave the material pressure commutator out of this upper estimate. Incompressibility and commuting constant-coefficient multipliers give
```
[u·∇,ℒ]q = Σ_j ∂_j [u_j,ℒ]q.
```
For the signed second Riesz transforms, use the classical Coifman–Meyer gradient commutator estimate ||∇[b,R_iR_j]f||_r ≤C||∇b||_p||f||_q when p,q,r>1 and 1/r=1/p+1/q. Verified source: Frid–Marroquin–Nariyoshi, Appendix B Theorem B.1(2), [arXiv:2010.04850, p.30](https://arxiv.org/pdf/2010.04850); original Coifman–Meyer 1975 DOI [10.1090/S0002-9947-1975-0380244-8](https://doi.org/10.1090/S0002-9947-1975-0380244-8). On smooth decaying full-space prefixes the theorem applies directly or by smooth density. Taking p=18/5,q=9/5,r=6/5 gives
```
||[u·∇,ℒ]q||_{6/5} ≤ C||G||_{18/5}||q||_{9/5} ≤ C||G||_{18/5}³.
```
Pair it with B⁰ in L⁶. Therefore **the whole actual nonviscous N_B pairing** obeys the same combined bound (including transport, whose exact signed contribution is preserved in the identity before applying this upper estimate):
```
|⟨B⁰,N_B⟩| ≤ C G_B^(1/2) Z^(1/6)(F₀+V₄)^(2/3)
⟨B⁰,N_B⟩ ≤ (ν/4)G_B+Cν^(−1) Z^(1/3)(F₀+V₄)^(4/3).
```
This supersedes the earlier paragraph's omitted-transport estimate. Apply once to the complete pairing; do NOT allocate a second ν/4 to the commutator. Combine it with the retained coercive 3νG_B/4. The actual mixed-viscous pairing M_B still remains signed and not proven controlled. Critical threshold and cumulative obstacles are unchanged: no universal dominance or proof of regularity. Independent mathematical reviewer verified both the norm/exponent derivation and precise commutator statement.
