# Coupled pressure contraction: exact inclusion in the signed record ledger
24 Dec 2026. **Exact continuum identities** on smooth sufficiently decaying R³ NS prefixes (or periodic smooth fields), fixed ν>0. All preceding 276+7 checks/closed sectors and existing dissipation allocations are preserved. No claim of global regularity, or a new sufficient-but-unproved estimate presented as progress.

## 1. Link the actual pressure Hessian to the *pressure contribution to P′*
Use G=∇u, S=sym G, Ω=skew G, ω=curl u, g=|ω|², q=tr G²=|S|²−g/2, K=∇²p, −Δp=q, K⁰=K+qI/3. In full-space or periodic integrated pairings (no moving cutoff):
```
∫ K:G² = ∫ p_ij (∂_k u_i)(∂_j u_k)
       = −(1/2)∫∂_j p ∂_j q = −(1/2)∫q².
```
The first integration by parts uses ∂_i∂_k u_i=0. Since K is symmetric and Ω²=(ωωᵀ−gI)/4, this is
```
C + (1/4)∫ω·Kω + (1/4)∫gq = −(1/2)∫q², C=∫K:S².
```
Define actual pressure contribution P′_p=−∫ω·Kω. Then exactly
```
P′_p = 4C+2∫q|S|².
```
For a traceless 3×3 symmetric S, tr S⁴=(|S|²)²/2 (Cayley–Hamilton), and Plancherel ||K||₂²=||q||₂². Let B=K+S², tr B=g/2, B⁰=B−gI/6, and choose the **nonnegative exact square**
```
F₀ = (1/2)||B⁰||₂².
```
No fit coefficient. Expand the square and eliminate C through the preceding pairing. With V₄=∫g², obtain
```
P′_p = 4F₀ − ||q||₂² − V₄/12.
```
This is the actual signed P′ source, not a pressure variance proxy or assumption. The trace V₄ portion of the full square is removed exactly: (1/2)||B||₂²=F₀+V₄/24. Negative q² and V₄/12 are algebraic parts of THIS SAME pressure term, not new physical dissipation or an extra available V₄ allocation. A moving spatial restriction would retain the pressure/transport boundary terms; this identity is asserted only on the unweighted full domain.

## 2. Causal coupling to the observed negative pressure contraction
Use material operator D_t=∂_t+u·∇. Full S equation
```
D_t S = −S²−Ω²−K+νΔS.
```
Define Q_p=(1/2)||K⁰||₂²=||q||₂²/3 and T=∫S:K². From the prior two spatial cancellations:
```
Q_p′=(4/3)T−(4/3)∫q tr G³−(4ν/3)∫q Σ_i tr[(∂_i G)²]−ν||∇K⁰||₂².
C′=∫S²:D_t K −2∫K:S³ −2∫tr(K S Ω²) −2T +2ν∫tr(K S ΔS).
```
The T contribution in C′ is exactly opposite to (3/2)Q_p′. Thus the pressure reaction observed in Q_p′ is an **internal signed exchange** when returning to the pressure-production square. It MUST NOT be counted both as a separate negative reserve and in the mixed strain-pressure derivative. From
```
F₀ = C+(3/2)Q_p+(1/2)||S²||₂²−V₄/24,
```
we get the exact T-free total:
```
F₀′ = ∫S²:D_t K −2∫K:S³ −2∫tr(K S Ω²) +2ν∫tr(K S ΔS)
      +2∫S³:D_t S
      −2∫q tr G³ −2ν∫q Σ_i tr[(∂_i G)²]
      −(3ν/2)||∇K⁰||₂² − V₄′/24.
```
Retain D_t K from actual pressure Poisson and material transport. V₄′ is the already-known full vorticity fourth-moment balance; not a new spending allocation. The signed sum has not been proved favorable. In particular removing a positive/negative T term alone is not a physical proof of damping F₀.

## 3. What dynamically changes the pressure contraction T?
Differentiate the actual full-domain tensor contraction:
```
T′ = −∫S²:K² −∫Ω²:K² −∫tr K³ +ν∫ΔS:K²
     +∫tr[(SK+KS)D_t K].
```
First term equals −||SK||₂²≤0 (geometric strain feedback). Second equals ||ΩK||₂²≥0 (rotation feedback). The last three are signed, not individually favorable. In the actual S eigenframe, T=∫Σ_i λ_i |K e_i|², so the two signed directions depend jointly on geometry and pressure. This gives exact causal source attribution to audit; the sign of their sum is NOT assumed universally. It also shows why the previously observed numerical compression-dominant reversal cannot be inferred merely from rotation or instantaneous viscosity.

## 4. Insert into the EXISTING physical record ledger
Use Z=||ω||₂², E=||u||₂²/2, H=P−D=Z′/2, D=ν||∇ω||₂², E′=−νZ, M=max Z, L=log(M/Z₀), dμ=dL/(2M²), w_t(s)=(M(s)^(-2)−M(t)^(-2))/4. Previous exact ledger:
```
J_r + ∫ D dμ = w_t(0)P(0)+∫₀ᵗ w_t(s) P′(s) ds.
```
The full unweighted production identity P′=||Sω||₂²+P′_p−2νT1, T1=Σ_i∫∂_iω·S∂_iω, now gives the *same* ledger:
```
J_r+∫D dμ = w_t(0)P(0)
 +∫₀ᵗ w_t [||Sω||₂²+4F₀−||q||₂²−V₄/12−2νT1]ds.
```
This is a replacement of the WHOLE pressure pairing, not an additional subtraction alongside the previously partitioned P′ ledger. If using the old partition, project/recombine exactly with all boundaries before using these full-domain identities.

Let W_t(s)=∫_s^t w_t(r)dr. The exact causal identity
```
∫₀ᵗ w_t F₀ = W_t(0)F₀(0)+∫₀ᵗ W_t F₀′
```
includes every reactivation/overlap, no window resetting. Substitution of the T-free F₀′ sum shows exactly why the favorable Q_p′ channel cannot simply be deducted a second time: the coupled C′ channel cancels T identically even in the causal integral. All original negative and positive quantities must be retained, and pressure coupling has been integrated into the original signed action without an invented dissipation account.

The previous exact record cost c_n ΔJ_r,n≥ν(log2)²/4, c_n=ν∫_{I_n}Z, implies hypothetical infinitely many record doublings with finite E₀ require J_r/N²→∞. This remains the target contradiction. The new cancellation does not yet bound the residual T-free active source by O(1+L²). No substitute open lemma is promoted; the original generic-source obligation is retained. The observed sign of T, even sustained for a short interval, is not enough because the actual pressure-production square can still be growing.

## 5. Numerical protocol and falsifiable test
Restore the last three checkpoints losslessly from the earlier committed part manifests (SHA matched exact archives). Evaluate on actual same-field periodic Fourier polynomials with fixed K26 and K31, pad n>6K (full generated polynomial tangent, not clipped at output). Direct F₀ derivative is ∫B⁰:D_tK+2∫tr(B⁰ S D_tS), independent of the T-free regroup. Compare source P′_p from direct ω–K pairing, the global matrix identity, Q_p′ from q_t=2tr(G∇u_t), and two F₀ derivatives. Numeric finite polynomial checks support the exact continuum algebra; they neither certify full continuum evolution nor general signs.
