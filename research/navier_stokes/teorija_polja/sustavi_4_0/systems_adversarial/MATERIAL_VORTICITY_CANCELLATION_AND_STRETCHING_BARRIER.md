# DRNAS — egzaktno poništavanje miješanog viskoznog člana i zajednički sat rastezanja
30.12.2026. **GLOBAL REGULARITY — OPEN.** Direct full-field improvement of [MAT-FRONT](COMMON_MATERIAL_SIGNED_WORK_FRONT_BARRIER.md) for all 28 surviving formal recurrent supports. No new reserves; 3/4 D3 untouched. We remove an entire apparent mixed term, identify the remaining geometric commutator, and derive one signed barrier with true negative diffusive terms rather than separately bounding them.

## 1. The curl relation removes the apparent mixed response identically
On a smooth finite-energy unforced incompressible R³ prefix, or periodic field with appropriate conventions, E=||u||²/2, Z=||ω||²/2, ω=curl u, S=sym∇u, α=Y/(2Z), H=α/Z, n=ω/√(2Z), ||n||₂=1 and div n=0.
The previous material curvature identity uses
    V=ν〈n,(ΔS)n〉+2ν〈Sn,Δn〉+ν²||Δn||²,
    C=2νΣ_k〈∂_k n,(∂_k u·∇)n〉,
    T=||D_t n||², Q_p=−〈n,(∇²p)n〉, G=T+Q_p+V+C,
    H'=(G−3α²)/Z.
Now use the ACTUAL relation Δu=−curl ω=−√(2Z)curl n, not independent u and ω. Since ΔS=sym∇Δu and div n=0,
    〈n,(ΔS)n〉
    =−√(2Z)∫ n·[(n·∇)curl n]
    =+√(2Z)∫ (curl n)·(n·∇)n
    =0.                                                      (1)
The last step follows from (n·∇)n=∇(|n|²/2)−n×curl n and div curl n=0. This is a true integral cancellation, not pointwise zero, not sign averaging, and not an independent extra dissipation. It holds at every actual smooth configuration, irrespective of initial conditions, pressure and frequency. Equivalently Σ〈∂_k n,(∂_k S)n〉=0 by integration by parts and symmetry of S. Any nonzero value in a numerical native partition is a discretization/representation residual until its continuum counterpart is established.

Let B=∇n (B_ij=∂_j n_i). Joint V+C now becomes exactly
    V+C=ν²||Δn||²+2ν∫ S:(BᵀB−BBᵀ).                   (2)
Proof: 2ν〈Sn,Δn〉=−2ν∫S:BBᵀ after (1); C=2ν∫S:BᵀB. The commutator only senses the non-normality of the actual vorticity-gradient matrix, not its scalar magnitude. If B=S_n+Ω_n, BᵀB−BBᵀ=2[S_n,Ω_n], and S:[S_n,Ω_n]=tr([S,S_n]Ω_n). It vanishes where B is normal or strain S and strain S_n commute; these are possible conditional sectors, NOT universal hypotheses.

**Independent integer Fourier check, performed:** on the periodic 2π box consider k₁=(1,0,0), k₂=(0,1,1), k₃=(−1,−1,−1), Fourier velocities u(k₁)=i(0,1,0), u(k₂)=(1,0,0), u(k₃)=(1,−1,0) and conjugates at negatives. All satisfy k·u=0. With unnormalized w=curl u, B_w=∇w, S2=2S, volume-averaged zero-mode convolution of all 12 ordered resonant triples returns integer complex results:
    mean wᵀ(ΔS2)w = 0,
    mean S2:B_wᵀB_w = 0,
    mean S2:B_w B_wᵀ = −12,
    mean S2:(B_wᵀB_w−B_w B_wᵀ)=+12.
Direct advection contraction 2 mean Σ∂w·(∂u·∇)w=0 (independently equal to B_wᵀB_w value). Integer complex convolution checked (1) and the C contraction equality for all 36 transverse amplitude choices using k fixed, first vectors (0,1,0),(0,0,1),(0,1,1); second (1,0,0),(0,1,−1),(1,1,−1); third (1,−1,0),(1,0,−1),(0,1,−1),(1,1,−2). This is an exact spatial test of legal configurations, not a time-evolution proof. Nonzero commutator sign reverses with u→−u. Both signs also occur for legal R³ compact solenoidal data: choose a smooth compact nonnegative cutoff η(x/L), periodic vector potential A for this mean-zero u, and u_L=curl(η(x/L)A). Derivatives through second order equal η times the periodic derivatives plus O(L^-1) on an O(L³) support. The unnormalized cubic commutator integral divided by L³ converges to the periodic mean times ∫η³, by periodic averaging, error terms vanish. Positive normalization of n preserves sign. Thus deleting the remaining commutator or imposing a universal favorable sign fails EVEN on legal initial states of R³. No inference about its integrated sign.

## 2. NEW exact spectral derivative grouping
Introduce actual normalized vorticity gradient λ=||∇n||², actual vorticity-weighted stretching σ=〈n,Sn〉. Then α=σ−νλ, λ≥0. Write
    D_t n=Sn+νΔn−α n.
Using div u=0 and the gradient commutator,
    λ' = −2〈Δn,Sn〉−2ν||Δn||²−2αλ−2Σ_k〈∂_k n,(∂_k u·∇)n〉.
Therefore after using (1), the entire combined viscous and transport response is
    V+C=−νλ'−ν²||Δn||²−2ναλ.                             (3)
On growth α>0, the latter two terms are nonpositive. λ' is a physical storage derivative, NOT an additional dissipation or a freely discardable endpoint. This is a useful exact sign improvement over the isolated +ν² term in the original grouping. (2) and (3) are equal representations of the SAME quantity. Never add them together.
Hence
    G=T+Q_p−νλ'−ν²||Δn||²−2ναλ.
To avoid a moving weight on λ', use the actual σ alongside α. Define the orthogonal components
    b=(S−σ)n, d=Δn+λ n (both L²-orthogonal to n),
    D_t n=b+νd,
    ||Δn||²=||d||²+λ².
Combining α'=G−α² and σ'=α'+νλ' gives the exact cancellation of the positive angular diffusive variance:
    σ' = Q_p+||b||²+2ν〈b,d〉−σ².                         (4)
All diffusion variance terms cancel in that combination; the mixed signed correlation 2ν〈b,d〉 remains. Direct differentiation of P/(2Z) reproduces (4) because P'=||Sω||²−〈ω,(∇²p)ω〉+2ν〈Sω,Δω〉 using (1). Thus no hidden sign convention or lost term.

## 3. Pressure expressed in one physical local/nonlocal combination
Pressure Hessian is not independently chosen. For the actual pressure,
    −Δp=|S|²−|ω|²/2,
    Q_p=∫∇p·(n·∇)n
       =−(1/2)∫ (Δp)|n|²−∫ ∇p·(n×curl n)
       =(1/2)∫ |S|²|n|²−(Z/2)||n||₄⁴−∫∇p·(n×curl n). (5)
This uses the solenoidal n and the same Lamb-vector identity as (1).
The negative concentration term −(Z/2)||n||₄⁴ is an exact contribution in this pressure representation; the signed pressure/Lamb correlation is essential and may compensate it. Do not separately add a trace/deviatoric pressure split to (5); it is an alternative representation of the SAME pressure work.
We now have one total physical residual
    R_σ = ||b||²+2ν〈b,d〉
          +(1/2)∫ |S|²|n|²−(Z/2)||n||₄⁴−∫∇p·(n×curl n),
    σ'=R_σ−σ².
No independent pressure sign, no universal pointwise absorption assumed. This names the remaining exact signed correlation instead of keeping a spurious ΔS term or treating the vorticity gradient independently of u.

## 4. Alternative one-barrier route with the extra negative actual diffusive clock
Define K=σ/Z=H+νλ/Z≥H. This is normalized real stretching BEFORE subtraction of νλ, not the same observable as H. Choose k0>0 with k0≥K(a)_+, define L_K=log(max(k0,K)/k0) (k0 strictly positive; if K(a)≤0 any k0>0). On J={K>k0}, σ>0. From (4),
    L_K'=1_J (R_σ/σ−σ−2α)
         =1_J (R_σ/σ−3α−νλ).                             (6)
The −νλ term is now a true nonpositive contribution regardless of α; it follows from the SAME identity, not a new budget. α may be negative off the advancing front; retain that sign.
Use the same global first-passage front F of ρ=log running max Z/Z(a), ρ'=1_F 2α. Define
    ℓ_K=∫_(F∩{K≤k0}) dρ ≤ k0 E(a)/ν
because H≤K≤k0 there and ordinary energy ledger pays ν/H. Define
    W_K=∫_J R_σ/σ dt − ν∫_J λ dt −3∫_(J\F) α dt,
    Ξ_K=W_K−(3/2)ρ.
Equation (6) gives, EXACTLY on every smooth prefix,
    L_K=Ξ_K+(3/2)ℓ_K.
Because H>0 on F and K≥H, exp(−L_K)=k0/max(k0,K)≤k0/H. The previously established ordinary front energy bound yields
    ∫_F exp(−Ξ_K)dρ ≤ k0 exp(3k0E(a)/(2ν)) E(a)/ν.        (7)
Thus a sufficient common upper barrier, OPEN, is
    W_K ≤ (3/2)ρ+log[(2+ρ)log(2+ρ)]+C_data
on a first-passage set with divergent ∫dρ/[(2+ρ)log(2+ρ)]. This would exclude infinite records on ALL 28 formal supports together. (7) is necessary, not proof of that upper barrier. K≥H means bounding K is potentially STRONGER than bounding H; if viscosity nearly cancels huge stretch, this route may overestimate H. The original signed H barrier remains available. Do not use (7) to claim equivalence or count the same energy twice. No new D3 expense.

## 5. What is actually gained, and remaining hole
DOKAZANO: (1) eliminates an entire mixed strain-Laplacian contribution for the true full field; (2) gives the geometric nonnormal commutator and genuine sign counter on legal fields; (3)–(5) turn viscous response into a storage derivative and explicit signed stretching–pressure reaction; (6)–(7) provide a joint matter clock retaining all drops and returns. 
OTVORENO: the cumulative upper bound of that same R_σ/σ after actual diffusive and return debit. The local negative concentration term does NOT by itself dominate the pressure/Lamb and mixed correlations. No universal regularity claim. CORE should audit both paths through (3) and (4), plus pressure integration by parts, zero denominators and cutoff localization; NEMESIS should measure the canceled ΔS contraction and true pressure/Lamb term on full fields, not just scalars. All 28 supports share the same target. 3/4 D3 untouched.
